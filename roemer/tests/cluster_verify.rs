//! Verification by duplicates (roadmap 3y-5) end to end, with two local workers (this machine, two working
//! folders): a job and its duplicate give "identical"; a perturbed output gives "differs" at the right place, or
//! "round-off" when the workers are on different platforms and the difference is at round-off level; a segment
//! (the duplicate stopped early) and a duplicate started from the running job's checkpoint compare the rows they
//! computed.
#![cfg(feature = "cluster")]
use std::path::{Path, PathBuf};
use std::process::Command;

struct Cluster {
    dir: PathBuf,
    worker_dirs: Vec<String>,
}

impl Cluster {
    /// A cluster with two local workers "a" and "b"; `extra_b` is added to b's entry.
    fn new(tag: &str, extra_b: &str) -> Cluster {
        let tag = format!("roemer-cluster-{tag}-{}", std::process::id());
        let dir = std::env::temp_dir().join(&tag);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("specs")).unwrap();
        let (wa, wb) = (format!(".{tag}-a"), format!(".{tag}-b"));
        let env = "env = [\"RAYON_NUM_THREADS=2\"]";
        std::fs::write(dir.join("workers.toml"), format!("[[worker]]\nname = \"a\"\nkinds = [\"cpu\"]\ndir = \"{wa}\"\n{env}\n\n[[worker]]\nname = \"b\"\nkinds = [\"cpu\"]\ndir = \"{wb}\"\n{env}\n{extra_b}\n")).unwrap();
        Cluster { dir, worker_dirs: vec![wa, wb] }
    }

    fn run(&self, args: &[&str]) -> String {
        self.ends_with(0, args)
    }

    /// Run a command that ends with this exit code.
    fn ends_with(&self, code: i32, args: &[&str]) -> String {
        let o = Command::new(env!("CARGO_BIN_EXE_roemer")).arg("cluster").args(args).env("ROEMER_CLUSTER_DIR", &self.dir).output().unwrap();
        assert_eq!(o.status.code(), Some(code), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
        String::from_utf8_lossy(&o.stdout).to_string()
    }

    fn add(&self, name: &str, spec: &str) -> String {
        let p = self.dir.join("specs").join(format!("{name}.job.toml"));
        std::fs::write(&p, spec).unwrap();
        self.run(&["add", p.to_str().unwrap()])
    }

    fn report(&self, job: &str) -> String {
        std::fs::read_to_string(self.dir.join("jobs").join(job).join("verify.txt")).unwrap()
    }
}

impl Drop for Cluster {
    fn drop(&mut self) {
        let home = std::env::var("HOME").unwrap();
        let _ = std::fs::remove_dir_all(&self.dir);
        for w in &self.worker_dirs {
            let _ = std::fs::remove_dir_all(format!("{home}/{w}"));
        }
    }
}

/// A series: name, column names, the data by column.
type Series = (String, Vec<String>, Vec<Vec<f64>>);

/// An HDF5 file in the layout of `roemer_core::run::output::RunOutput` (a group per series with a "columns"
/// attribute, a float64 dataset per column).
fn write_h5(path: &Path, series: &[Series]) {
    use hdf5_pure::{AttrValue, FileBuilder};
    let mut b = FileBuilder::new();
    for (name, cols, data) in series {
        let mut g = b.create_group(name);
        g.set_attr("columns", AttrValue::String(cols.join(",")));
        for (c, col) in cols.iter().enumerate() {
            g.create_dataset(col).with_f64_data(&data[c]);
        }
        b.add_group(g.finish());
    }
    std::fs::write(path, b.finish().unwrap()).unwrap();
}

/// Every series of an HDF5 file as (name, columns, data by column).
fn read_h5(path: &Path) -> Vec<Series> {
    use hdf5_pure::{AttrValue, File};
    let f = File::from_bytes(std::fs::read(path).unwrap()).unwrap();
    let mut out = Vec::new();
    for g in f.root().groups().unwrap() {
        let cols: Vec<String> = match f.group(&g).unwrap().attrs().unwrap().get("columns") {
            Some(AttrValue::String(s)) | Some(AttrValue::AsciiString(s)) => s.split(',').map(String::from).collect(),
            _ => panic!("no columns"),
        };
        let data = cols.iter().map(|c| f.dataset(&format!("{g}/{c}")).unwrap().read_f64().unwrap()).collect();
        out.push((g, cols, data));
    }
    out
}

/// The roemer binary (this crate's own), which the jobs run as `roemer run`. Kept as an option: a job can also
/// copy a prepared HDF5 file instead.
fn roemer_exe() -> Option<PathBuf> {
    Some(PathBuf::from(env!("CARGO_BIN_EXE_roemer")))
}

const RUN_FILE: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 17\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.2\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"constraints\"\nevery = 0.05\nlevel = 1\nr_in = 1.5\nr_out = 2.2\n[[observe]]\nkind = \"track\"\nevery = 0.05\n";

/// A job with `verify = true` runs on both workers and the outputs are identical; perturbing one value of the
/// duplicate's HDF5 output gives "differs" at that row and column, and the tolerance rule between platforms.
#[test]
fn duplicates_are_identical_and_a_perturbed_output_differs() {
    let cluster = Cluster::new("verify", "");
    std::fs::write(cluster.dir.join("specs/tiny.toml"), RUN_FILE).unwrap();
    // the real thing when the workspace has built roemer; otherwise an HDF5 output made here, copied by the job
    let command = match roemer_exe() {
        Some(bin) => format!("{} run --out $JOB/out $JOB/tiny.toml", bin.display()),
        None => {
            eprintln!("roemer not built: the job copies a prepared HDF5 file");
            let t: Vec<f64> = (0..3).map(|i| 0.1 * i as f64).collect();
            let h: Vec<f64> = t.iter().map(|t| 1e-3 * (1.0 + t).sin()).collect();
            let m: Vec<f64> = t.iter().map(|t| 2e-4 * (1.0 - t).exp()).collect();
            let x: Vec<f64> = t.iter().map(|t| 0.05 + 1e-3 * t * t).collect();
            let cols = |c: &[&str]| c.iter().map(|c| c.to_string()).collect::<Vec<_>>();
            let series = [("constraints".to_string(), cols(&["t", "H_rms", "M_rms"]), vec![t.clone(), h, m]), ("track".to_string(), cols(&["t", "x1", "y1", "z1"]), vec![t, x.clone(), x.clone(), x])];
            write_h5(&cluster.dir.join("specs/tiny.h5"), &series);
            "cp $JOB/tiny.h5 $JOB/out/tiny.h5".to_string()
        }
    };
    let inputs = if roemer_exe().is_some() { "[\"tiny.toml\"]" } else { "[\"tiny.h5\"]" };
    // and a CSV whose "seconds" column (a wall-clock time: not compared) differs between the two runs
    let csv = r#"{ echo t,x,seconds; for i in 0 1 2 3; do echo $i,$(awk "BEGIN { printf \"%.17g\", sin($i) }"),$RANDOM; done; } > $JOB/out/series.csv"#;
    let out = cluster.add("tiny", &format!("name = \"tiny\"\ncommit = \"none\"\nverify = true\ninputs = {inputs}\ncommand = '''\n{command}\n{csv}\n'''\n"));
    assert!(out.contains("queued tiny.verify"), "{out}");
    let out = cluster.run(&["run", "1"]);
    assert!(out.contains("tiny: identical"), "{out}");
    let status = cluster.run(&["status"]);
    let line = status.lines().find(|l| l.starts_with("tiny ")).unwrap();
    assert!(line.contains("verify: identical"), "{status}");
    // the job and its duplicate ran on different workers
    let (wa, wb) = (status.lines().find(|l| l.starts_with("tiny ")).unwrap(), status.lines().find(|l| l.starts_with("tiny.verify ")).unwrap());
    assert_ne!(wa.split_whitespace().nth(3), wb.split_whitespace().nth(3), "{status}");
    let report = cluster.report("tiny");
    assert!(report.starts_with("verdict: identical (bit for bit"), "{report}");
    assert!(report.contains("out/tiny.h5 constraints: 3 rows identical"), "{report}");
    assert!(report.contains("out/tiny.h5 track: 3 rows identical"), "{report}");
    assert!(report.contains("out/series.csv: 4 rows identical"), "{report}");
    assert!(std::fs::read_to_string(cluster.dir.join("verify-summary.txt")).unwrap().starts_with("tiny: verdict: identical"));

    // one value of the duplicate's output changed: row 2, column x1 of the puncture track
    let h5 = cluster.dir.join("jobs/tiny.verify/result/out/tiny.h5");
    let original = std::fs::read(&h5).unwrap();
    let perturb = |rel: f64| {
        std::fs::write(&h5, &original).unwrap();
        let mut s = read_h5(&h5);
        let c = s.iter_mut().find(|x| x.0 == "track").unwrap();
        let k = c.1.iter().position(|n| n == "x1").unwrap();
        c.2[k][1] *= 1.0 + rel;
        write_h5(&h5, &s);
    };
    perturb(1e-6);
    let o = cluster.ends_with(1, &["compare", "tiny"]);
    assert!(o.contains("tiny: differs"), "{o}{}", cluster.report("tiny"));
    let report = cluster.report("tiny");
    assert!(report.starts_with("verdict: differs (on one platform"), "{report}");
    let line = report.lines().find(|l| l.starts_with("out/tiny.h5 track")).unwrap();
    assert!(line.contains("3 rows, differing values: 1; first at row 2 (t = 0.1"), "{report}");
    assert!(line.contains("column x1"), "{report}");
    assert!(report.contains("out/tiny.h5 constraints: 3 rows identical"), "{report}");
    let status = cluster.run(&["status"]);
    assert!(status.lines().find(|l| l.starts_with("tiny ")).unwrap().contains("verify: differs"), "{status}");

    // worker b on another platform: a last-bits difference is round-off, a larger one still differs
    let workers = std::fs::read_to_string(cluster.dir.join("workers.toml")).unwrap();
    std::fs::write(cluster.dir.join("workers.toml"), format!("{workers}platform = \"windows\"\n")).unwrap();
    perturb(4e-16);
    let o = cluster.run(&["compare", "tiny"]);
    assert!(o.contains("tiny: round-off"), "{o}{}", cluster.report("tiny"));
    let report = cluster.report("tiny");
    assert!(report.contains("the platforms differ (linux, windows)") && report.contains("not an error of the run"), "{report}");
    perturb(1e-6);
    let o = cluster.ends_with(1, &["compare", "tiny"]);
    assert!(o.contains("tiny: differs"), "{o}{}", cluster.report("tiny"));
    assert!(cluster.report("tiny").starts_with("verdict: differs (beyond the round-off"), "{}", cluster.report("tiny"));
    // a missing output is a difference too
    std::fs::remove_file(&h5).unwrap();
    let o = cluster.ends_with(1, &["compare", "tiny"]);
    assert!(o.contains("tiny: differs"), "{o}{}", cluster.report("tiny"));
    assert!(cluster.report("tiny").contains("problem: out/tiny.h5: missing in the duplicate"));
}

/// A segment: the duplicate is stopped after its time limit, and the rows both runs wrote are compared.
#[test]
fn a_segment_compares_the_rows_both_runs_have() {
    let cluster = Cluster::new("segment", "");
    // 30 rows, one every 0.2 s, into a partial file renamed when complete (as roemer's testbeds do)
    let out = cluster.add(
        "slow",
        "name = \"slow\"\ncommit = \"none\"\nverify = true\nverify_minutes = 0.04\ncommand = '''\necho t,x > $JOB/out/s.csv.partial\nfor i in $(seq 1 30); do echo $i,$((i * i)) >> $JOB/out/s.csv.partial; sleep 0.2; done\nmv $JOB/out/s.csv.partial $JOB/out/s.csv\n'''\n",
    );
    assert!(out.contains("the first 0.04 minutes"), "{out}");
    let out = cluster.run(&["run", "1"]);
    assert!(out.contains("slow: identical"), "{out}");
    let status = cluster.run(&["status"]);
    assert!(status.lines().find(|l| l.starts_with("slow.verify ")).unwrap().contains("exit segment"), "{status}");
    let report = cluster.report("slow");
    assert!(report.contains("a segment from the start"), "{report}");
    let rows: usize = report.lines().find(|l| l.starts_with("out/s.csv:")).unwrap().split_whitespace().nth(1).unwrap().parse().unwrap();
    assert!(rows > 3 && rows < 30, "{report}");
    // the segment's command was really stopped
    let home = std::env::var("HOME").unwrap();
    let partial = format!("{home}/{}/jobs/slow.verify/out/s.csv.partial", cluster.worker_dirs[1]);
    let partial = if Path::new(&partial).exists() { partial } else { format!("{home}/{}/jobs/slow.verify/out/s.csv.partial", cluster.worker_dirs[0]) };
    let n = std::fs::read_to_string(&partial).unwrap().lines().count();
    std::thread::sleep(std::time::Duration::from_millis(600));
    assert_eq!(std::fs::read_to_string(&partial).unwrap().lines().count(), n, "the segment still runs");
}

/// A duplicate started from the running job's folder (its checkpoint) computes the rest; the rows that came with
/// the copy are skipped.
#[test]
fn a_duplicate_from_the_checkpoint_checks_the_rest() {
    let cluster = Cluster::new("from-ck", "");
    // resumable: the output itself is the checkpoint (the number of rows written)
    cluster.add(
        "count",
        "name = \"count\"\ncommit = \"none\"\ncommand = '''\n[ -s $JOB/out/c.csv ] || echo n,v > $JOB/out/c.csv\nn=$(($(wc -l < $JOB/out/c.csv) - 1))\nwhile [ $n -lt 25 ]; do n=$((n + 1)); echo $n,$((n * 7 % 11)) >> $JOB/out/c.csv; sleep 0.1; done\n'''\n",
    );
    assert!(cluster.run(&["dispatch"]).contains("count → a"));
    std::thread::sleep(std::time::Duration::from_millis(1000));
    let out = cluster.run(&["verify", "count", "--from-checkpoint"]);
    assert!(out.contains("from the latest checkpoint to the end"), "{out}");
    let out = cluster.run(&["run", "1"]);
    assert!(out.contains("count.verify → b"), "{out}");
    assert!(out.contains("count: identical"), "{out}");
    let report = cluster.report("count");
    let line = report.lines().find(|l| l.starts_with("out/c.csv:")).unwrap();
    // some rows came with the copy and were skipped, the rest compared
    let skipped: usize = line.split("after ").nth(1).unwrap().split_whitespace().next().unwrap().parse().unwrap();
    let rows: usize = line.split_whitespace().nth(1).unwrap().parse().unwrap();
    assert!(skipped > 0 && rows > 0, "{report}");
    assert_eq!(skipped + rows, 25, "{report}");
}

/// The exit code of `compare` is for scripts: 0 the results agree, 1 they differ, 2 nothing could be compared.
#[test]
fn compare_says_with_its_exit_code_whether_results_agree() {
    let cluster = Cluster::new("codes", "");
    let folder = |name: &str, rows: &str| {
        let d = cluster.dir.join(name);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("x.csv"), format!("t,y\n{rows}")).unwrap();
        d.to_str().unwrap().to_string()
    };
    let (a, same, other, none) = (folder("a", "0,1.5\n"), folder("same", "0,1.5\n"), folder("other", "0,1.25\n"), folder("none", ""));
    let empty = cluster.dir.join("empty");
    std::fs::create_dir_all(&empty).unwrap();
    let empty = empty.to_str().unwrap();
    assert!(cluster.ends_with(0, &["compare", &a, &same]).contains("verdict: identical"));
    assert!(cluster.ends_with(1, &["compare", &a, &other]).contains("verdict: differs"));
    assert!(cluster.ends_with(1, &["compare", &a, empty]).contains("missing in the duplicate"));
    assert!(cluster.ends_with(2, &["compare", &none, &none]).contains("verdict: inconclusive"));
    assert!(cluster.ends_with(2, &["compare", empty, empty]).contains("verdict: inconclusive"));
    // a folder that is not there is a mistake, not a difference; so is a job that is not there
    cluster.ends_with(2, &["compare", &a, "no-such-folder"]);
    cluster.ends_with(2, &["compare", "no-such-folder", "nor-this"]);
    cluster.ends_with(2, &["compare", "no-such-job"]);
}
