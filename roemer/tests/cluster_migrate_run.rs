//! `roemer cluster migrate` with a real run: a black-hole run file is stopped on one worker (this machine, another working folder)
//! after some of its steps, its folder with the checkpoint moved, and `roemer run` finishes it on the other. The output and the
//! state of the last step are identical in every bit to those of the run that was never stopped.
#![cfg(feature = "cluster")]

use numerical_relativity::run::checkpoint;
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

const RUN_FILE: &str = r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 17
levels = 2
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 3.0
[evolution.damping]
kappa1 = 0.02
[checkpoint]
keep_last = true
[[observe]]
kind = "constraints"
every = 0.5
level = 1
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "track"
every = 0.1
"#;

/// The steps of the run (0.25 × 0.4 = 0.1 each).
const STEPS: usize = 30;

/// Not a test: the program of the job's first start, on worker a. It is what `roemer run` does, with a checkpoint at every step
/// instead of every 15 minutes, and a pause at every progress line (every ten steps), so that also a fast machine is still
/// running when the test stops it.
#[test]
#[ignore = "the first start of the migrated job, started by a_real_run_migrates_and_equals_the_straight_one"]
fn first_start() {
    let Ok(job) = std::env::var("ROEMER_TEST_MIGRATED_JOB") else { return };
    let job = PathBuf::from(job);
    let rf = numerical_relativity::run::runfile::parse(&std::fs::read_to_string(job.join("bh.toml")).unwrap()).unwrap();
    run_with(&rf, "bh", &job.join("out"), &[], &RunOptions::default().checkpoint_minutes(0.0), |l| {
        println!("{l}");
        if l.contains(" / 3 (") {
            std::thread::sleep(Duration::from_millis(1000));
        }
    })
    .unwrap();
}

/// The cluster's folder and the workers' folders, removed at the end.
struct Cluster {
    dir: PathBuf,
    workers: [PathBuf; 2],
}

impl Cluster {
    fn new() -> Self {
        let tag = format!("roemer-cluster-migrate-run-{}", std::process::id());
        let dir = std::env::temp_dir().join(&tag);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("specs")).unwrap();
        let home = PathBuf::from(std::env::var("HOME").unwrap());
        let names = [format!(".{tag}-a"), format!(".{tag}-b")];
        let worker = |n: &str, d: &str| format!("[[worker]]\nname = \"{n}\"\nkinds = [\"cpu\"]\ndir = \"{d}\"\nenv = [\"RAYON_NUM_THREADS=2\"]\n");
        std::fs::write(dir.join("workers.toml"), worker("a", &names[0]) + &worker("b", &names[1])).unwrap();
        Self { dir, workers: names.map(|n| home.join(n)) }
    }

    fn run(&self, args: &[&str]) -> String {
        let o = Command::new(env!("CARGO_BIN_EXE_roemer")).arg("cluster").args(args).env("ROEMER_CLUSTER_DIR", &self.dir).output().unwrap();
        assert!(o.status.success(), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout).to_string()
    }
}

impl Drop for Cluster {
    fn drop(&mut self) {
        // nothing of a failed test goes on running
        let _ = Command::new(env!("CARGO_BIN_EXE_roemer")).args(["cluster", "cancel", "bh"]).env("ROEMER_CLUSTER_DIR", &self.dir).output();
        for d in [&self.dir, &self.workers[0], &self.workers[1]] {
            let _ = std::fs::remove_dir_all(d);
        }
    }
}

/// The step a checkpoint was written before.
fn step_of(path: &Path) -> usize {
    numerical_relativity::run::resume::open(path, None, false, &mut |_| {}).unwrap().unwrap().clock.step
}

#[test]
fn a_real_run_migrates_and_equals_the_straight_one() {
    let bin = env!("CARGO_BIN_EXE_roemer");
    let c = Cluster::new();
    std::fs::write(c.dir.join("specs/bh.toml"), RUN_FILE).unwrap();
    // never stopped, with the program itself
    let straight = c.dir.join("straight");
    let o = Command::new(bin).args(["run", "--out"]).arg(&straight).arg(c.dir.join("specs/bh.toml")).env("RAYON_NUM_THREADS", "2").output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stdout));

    // the job: with a checkpoint `roemer run` continues, without one it starts
    let spec = format!(
        "name = \"bh\"\ncommit = \"none\"\ninputs = [\"bh.toml\"]\ncommand = '''\nif [ -f $JOB/out/checkpoints/bh.ckpt ]; then\n  '{bin}' run --out $JOB/out $JOB/bh.toml > $JOB/second.log 2>&1\nelse\n  ROEMER_TEST_MIGRATED_JOB=$JOB '{}' --ignored --exact first_start --nocapture > $JOB/first.log 2>&1\nfi\n'''\n",
        std::env::current_exe().unwrap().display()
    );
    std::fs::write(c.dir.join("specs/bh.job.toml"), spec).unwrap();
    c.run(&["add", c.dir.join("specs/bh.job.toml").to_str().unwrap()]);
    assert!(c.run(&["dispatch"]).contains("bh → a"));
    // some way into the run
    let job_a = c.workers[0].join("jobs/bh");
    let log_a = || std::fs::read_to_string(job_a.join("first.log")).unwrap_or_default();
    let t = Instant::now();
    while !log_a().contains("t = 1.000 / 3") {
        assert!(t.elapsed() < Duration::from_secs(120) && !job_a.join("exit").exists(), "the first start does not get to step 10: {}", log_a());
        std::thread::sleep(Duration::from_millis(50));
    }
    c.run(&["migrate", "bh"]);
    // the process on a is gone
    let last = log_a();
    std::thread::sleep(Duration::from_millis(500));
    assert_eq!(log_a(), last, "the stopped run still goes on");
    assert!(!last.contains("completed"), "the run ended before it was moved: {last}");
    // its checkpoint came along, from the middle of the run
    let moved = step_of(&c.dir.join("jobs/bh/moved/out/checkpoints/bh.ckpt"));
    assert!((10..STEPS).contains(&moved), "stopped at step {moved}");

    let out = c.run(&["run", "1"]);
    assert!(out.contains("bh → b"), "{out}");
    let result = c.dir.join("jobs/bh/result");
    let second = std::fs::read_to_string(result.join("second.log")).unwrap();
    assert!(second.contains(&format!("resuming at step {moved} ")), "{second}");

    // every series, and the state of the last step
    let read = |d: &Path| RunOutput::read(&d.join("bh.h5")).unwrap();
    let (a, b) = (read(&straight), read(&result.join("out")));
    assert!(b.attr(numerical_relativity::run::RESUMED_BY).is_some() && a.attr(numerical_relativity::run::RESUMED_BY).is_none());
    assert_eq!(a.attr("result"), b.attr("result"));
    assert!(a.attr("result").unwrap().starts_with("completed"));
    let bits = |rows: &[Vec<f64>]| rows.iter().map(|r| r.iter().map(|v| v.to_bits()).collect::<Vec<_>>()).collect::<Vec<_>>();
    assert_eq!(a.all_series().map(|(n, _)| n).collect::<Vec<_>>(), b.all_series().map(|(n, _)| n).collect::<Vec<_>>());
    let mut rows = 0;
    for (n, s) in a.all_series() {
        assert_eq!(bits(&s.rows), bits(&b.series(n).unwrap().rows), "series {n}");
        rows += s.rows.len();
    }
    assert_eq!(a.series("track").unwrap().rows.len(), STEPS + 1);
    let last = |d: &Path| {
        let p = d.join("checkpoints/bh.ckpt");
        assert_eq!(step_of(&p), STEPS);
        checkpoint::read(&p, &|_| true).unwrap().sections
    };
    let (x, y) = (last(&straight), last(&result.join("out")));
    assert_eq!(x.len(), y.len());
    let mut values = 0;
    for (p, q) in x.iter().zip(&y).filter(|(p, _)| p.name != "output") {
        assert_eq!(p.name, q.name);
        match (p.as_f64(), q.as_f64()) {
            (Some(u), Some(v)) => {
                let bad = u.iter().zip(v).filter(|(u, v)| u.to_bits() != v.to_bits()).count();
                assert!(u.len() == v.len() && bad == 0, "{}: {bad} of {} values differ", p.name, u.len());
                values += u.len();
            }
            _ => assert!(p.as_bytes() == q.as_bytes(), "{}: other bytes", p.name),
        }
    }
    assert!(values > 17 * 17 * 17 * 2 * 20, "the whole state: {values} values");
    println!("a black-hole run migrated at step {moved} of {STEPS} and finished by `roemer run` on another worker: {rows} rows and {values} values of the last state identical to the straight run's");
}
