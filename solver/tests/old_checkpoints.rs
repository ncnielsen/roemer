//! Every checkpoint of an earlier version goes on in this one, and every kind of checkpoint has one. What is compared and how a version adds its own: `common/old_checkpoints.rs`.

#[path = "common/equality.rs"]
mod equality;
#[path = "common/old_checkpoints.rs"]
mod old;

use equality::scratch;
use old::{Last, Old};
use roemer_core::run::checkpoint;
use roemer_core::run::simulation::{CheckpointConfig, CpuLinear, CpuZ4c, Evolver, Gauge, Integrator, Observer, Simulation, View};
use roemer_core::spacetime::linear::{LinearBoundary, LinearGrid};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::collections::BTreeSet;
use std::path::Path;
use std::sync::{Arc, Mutex};

#[test]
fn every_old_checkpoint_goes_on() {
    let processor = old::Devices::default();
    let run = |text: &str, dir: &Path, stop| old::run(&processor, text, dir, stop);
    // (two of them solve for a star with a table, which takes most of the time)
    let at_once = std::thread::available_parallelism().map_or(1, |n| n.get().min(4));
    old::each(&old::all(), at_once, |o| {
        write_table_if_missing(o);
        let dir = scratch(&format!("old_{}", o.name.replace('/', "_")));
        if o.cards == 0 {
            o.write_if_missing(&dir.join("written"), &o.text, run);
        } else if !o.path("ckpt.gz").exists() {
            println!("{}: missing; the GPU crate's test old_checkpoints_on_the_card writes it", o.name);
            assert!(old::records("new"));
            return;
        }
        let t = std::time::Instant::now();
        o.go_on(&dir.join("continued"), &o.text, run);
        println!("  {:.1} s", t.elapsed().as_secs_f64());
        std::fs::remove_dir_all(dir).unwrap();
    });
}

/// The table of an equation of state that `o` names as `FOLDER/table.h5`: a small synthetic one, kept beside the checkpoints because its content belongs to
/// their identity.
fn write_table_if_missing(o: &Old) {
    use roemer_core::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let path = o.path("toml").with_file_name("table.h5");
    if o.text.contains(path.to_str().unwrap()) && !path.exists() {
        assert!(old::records("new"), "{} is missing", path.display());
        let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [21, 7, 4], 1e-3);
        t.set_composition(roemer_core::hydro::neutrinos::model_composition);
        t.write_stellarcollapse(&path, 0.0).unwrap();
    }
}

/// A program of its own around one grid, as in the guide's chapter on the library: it has no run file.
struct Program {
    name: &'static str,
    evolver: fn() -> Box<dyn Evolver>,
}

/// A wave of the metric on flat space, a sum of polynomials so that no mathematics library is needed.
fn bump(x: [f64; 3]) -> f64 {
    1e-3 / (1.0 + x[0] * x[0] + 2.0 * x[1] * x[1] + 3.0 * (x[2] - 0.2) * (x[2] - 0.2))
}

const PROGRAMS: [Program; 2] = [
    Program {
        name: "program_z4c",
        evolver: || {
            let mut g = Z4cGrid::new_with_maxwell(9, 0.5, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| ([1.0 + bump(x), 0.0, 0.0, 1.0 - bump(x), 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
            Box::new(CpuZ4c::new(g, Gauge::default(), Integrator::LowStorageRk4, 0.1))
        },
    },
    Program {
        name: "program_linear",
        evolver: || {
            let mut g = LinearGrid::new(9, 0.5, LinearBoundary::Sommerfeld);
            g.fill(|x| std::array::from_fn(|f| (1.0 + f as f64) * bump(x)));
            Box::new(CpuLinear::new(g, 0.1))
        },
    },
];

const STEPS: usize = 6;
const STOP: usize = 3;
const META: [f64; 2] = [0.25, -3.0];

/// Rows (step, t, χ, K̂) at the middle of the grid, kept in the checkpoint.
struct Middle(Arc<Mutex<Vec<[f64; 4]>>>);

impl Observer for Middle {
    fn observe(&mut self, v: &View, _: &mut dyn FnMut(&roemer_core::analysis::sphere::SphereQuadrature) -> Vec<[f64; 2]>) {
        if v.sample_step {
            let row = [v.step as f64, v.t, v.grid.get(4, 4, 4, roemer_core::spacetime::z4c::Z_CHI), v.grid.get(4, 4, 4, roemer_core::spacetime::z4c::Z_KHAT)];
            self.0.lock().unwrap().push(row);
        }
    }
    fn checkpoint_state(&self) -> Vec<f64> {
        self.0.lock().unwrap().iter().flatten().copied().collect()
    }
    fn restore(&mut self, state: &[f64]) {
        *self.0.lock().unwrap() = state.chunks_exact(4).map(|c| c.try_into().unwrap()).collect();
    }
}

impl Program {
    /// Run with checkpoints at `ck`, from the one there, up to the step `stop` or to the end: the rows, and those that the checkpoint gave.
    fn run(&self, ck: &Path, stop: Option<usize>) -> (Vec<[f64; 4]>, Vec<[f64; 4]>) {
        let rows = Arc::new(Mutex::new(Vec::new()));
        let begun = ck.exists();
        let mut sim = Simulation::new((self.evolver)(), STEPS as f64 * 0.125, 0.25);
        assert_eq!(sim.steps(), STEPS);
        sim.sample_every(1).observe(Box::new(Middle(rows.clone())));
        sim.checkpoint(CheckpointConfig::new(ck, 1e9, self.name).meta(META.to_vec()), &mut |_| {}).unwrap();
        let resumed = rows.lock().unwrap().clone();
        assert_eq!(sim.resumed_meta(), begun.then_some(&META[..]), "{}: whether it goes on", self.name);
        sim.run_until(|_| {}, stop).unwrap();
        let end = rows.lock().unwrap().clone();
        (end, resumed)
    }
}

#[test]
fn a_program_of_its_own_goes_on() {
    old::each(&old::programs(), 1, |o| {
        let p = PROGRAMS.iter().find(|p| o.name.ends_with(&format!("/{}", p.name))).unwrap_or_else(|| panic!("{}: neither a run file nor a program of this test", o.name));
        let dir = scratch(&format!("old_{}", o.name.replace('/', "_")));
        let ck = dir.join("run.ckpt");
        std::fs::write(&ck, old::load(&o.path("ckpt.gz"))).unwrap();
        // (the state is that of the checkpoint of the last step)
        let (_, resumed) = p.run(&ck, Some(STEPS));
        let state = old::state_digest(&checkpoint::read(&ck, &|_| true).unwrap().sections);
        let (rows, _) = p.run(&ck, None);
        assert_eq!((rows.len(), resumed.len()), (STEPS + 1, STOP), "{}", o.name);
        assert!(rows.iter().enumerate().all(|(i, r)| r[0] == i as f64), "{}: {rows:?}", o.name);
        let largest = (0..4).map(|c| rows.iter().map(|r| r[c].abs()).fold(0.0, f64::max)).collect();
        o.compare(&[Last { series: "middle".into(), row: rows[STEPS].to_vec(), largest }], &state);
        std::fs::remove_dir_all(dir).unwrap();
    });
}

/// `ROEMER_RECORD_CHECKPOINTS=programs/VERSION`: the checkpoints of the two programs, where they are missing in that version's folder.
#[test]
fn the_programs_checkpoints_are_written_when_asked_for() {
    let Some(version) = std::env::var("ROEMER_RECORD_CHECKPOINTS").ok().and_then(|v| v.strip_prefix("programs/").map(str::to_string)) else { return };
    for p in &PROGRAMS {
        let to = old::folder().join(&version).join(format!("{}.ckpt.gz", p.name));
        if !to.exists() {
            let dir = scratch(p.name);
            p.run(&dir.join("run.ckpt"), Some(STOP));
            old::store(&dir.join("run.ckpt"), &to);
            std::fs::remove_dir_all(dir).unwrap();
        }
    }
}

/// Every section and every system that a checkpoint of this version can hold is in one of the old checkpoints: what is new needs one too.
#[test]
fn every_section_and_every_system_has_an_old_checkpoint() {
    let (mut sections, mut systems, mut bytes) = (BTreeSet::new(), BTreeSet::new(), 0);
    for p in old::files("ckpt.gz") {
        let ck = checkpoint::Checkpoint::from_bytes(&old::load(&p.with_extension("ckpt.gz")), &|_| true).unwrap();
        systems.insert(ck.header["system"].as_str().unwrap().to_string());
        sections.extend(ck.sections.iter().map(|s| format!("{} {} v{}", general(&s.name), if s.as_f64().is_some() { "f64" } else { "bytes" }, s.version)));
    }
    for d in std::fs::read_dir(old::folder()).unwrap().map(|d| d.unwrap().path()).filter(|d| d.is_dir()) {
        bytes += std::fs::read_dir(d).unwrap().map(|f| f.unwrap().metadata().unwrap().len()).sum::<u64>();
    }
    println!("{} sections, {} systems, {bytes} bytes in all", sections.len(), systems.len());

    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/..");
    let recorded = std::fs::read_to_string(format!("{root}/tools/stable-interface/recorded/formats.txt")).unwrap();
    let known: BTreeSet<String> = recorded.lines().filter_map(|l| l.strip_prefix("section  ")).map(|l| l.split_once(' ').map(|(n, rest)| format!("{} {rest}", general(n))).unwrap()).collect();
    assert!(known.len() > 20, "the list of sections was not read");
    let missing: Vec<_> = known.difference(&sections).collect();
    assert!(missing.is_empty(), "no old checkpoint has these sections: {missing:?}. Add a small run that writes them (common/old_checkpoints.rs)");

    let source = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/src/run/system.rs")).unwrap();
    let mut known: BTreeSet<String> = source.lines().filter(|l| l.trim_start().starts_with("SystemKind::")).filter_map(|l| l.split_once("=> \"")?.1.split_once("\".into()")).map(|(n, _)| n.to_string()).collect();
    assert_eq!(known.len(), 5, "SystemKind::name was not read: {known:?}");
    known.extend([roemer_core::spacetime::gh::run::KIND, roemer_core::spacetime::sgb::run::KIND].map(|k| k.name()));
    let missing: Vec<_> = known.difference(&systems).collect();
    assert!(missing.is_empty(), "no old checkpoint of these systems: {missing:?}");
}

/// A section's name with its numbers, or what stands for them in the recorded list, as `#`.
fn general(name: &str) -> String {
    name.split('/').map(|p| if p.starts_with('{') || p.parse::<usize>().is_ok() { "#" } else { p }).collect::<Vec<_>>().join("/")
}
