//! How runs start, go on and branch, of every system, to compare two versions of the program:
//!
//! ```text
//! begin_runs make OUT [CHECKPOINTS]   # straight, stopped, resumed, branched and refused runs; the checkpoints of another OUT instead of its own
//! begin_runs compare A B              # everything both hold; exit code 1 when something differs
//! ```
//!
//! Compared bit for bit: every row of every series, every attribute of the output, the header and every section of the
//! checkpoint of the last step, and the log. Left out: times on the clock and the folder's name; a checkpoint's checksum where A
//! and B branched from different files. In each folder a resumed run is compared with the straight one as well.

#[path = "../tests/common/equality.rs"]
mod equality;
#[path = "../tests/common/imposed.rs"]
mod imposed;

use equality::NAME;
use numerical_relativity::run::checkpoint::{self, Checkpoint, Payload};
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};
use numerical_relativity::run::simulation::{CheckpointConfig, ConstraintNorms, CpuZ4c, Integrator, Simulation};
use numerical_relativity::spacetime::{gh, sgb};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

/// What a case's runs are read by.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    File,
    Gh,
    Sgb,
    Library,
}

struct Case {
    name: &'static str,
    kind: Kind,
    text: String,
    /// The number of steps, where the last step's checkpoint is not kept by the run itself.
    steps: usize,
    branches: bool,
}

fn cases() -> Vec<Case> {
    let mut all: Vec<Case> = imposed::files()
        .iter()
        .map(|f| Case { name: f.name, kind: Kind::File, text: f.without_the_key(), steps: 0, branches: f.name != "cosmology" })
        .collect();
    // (an observer whose finds others share, and that a branch carries over)
    all[0].text.push_str("[[observe]]\nkind = \"horizon\"\nevery = 0.2\nr0 = 0.7\n");
    let of = |name, kind, text: &str, steps| Case { name, kind, text: text.into(), steps, branches: false };
    all.push(of("gh", Kind::Gh, &equality::gh(false), equality::STEPS));
    all.push(of("gh_from_horizon", Kind::Gh, &equality::gh(true), equality::STEPS));
    all.push(of("sgb", Kind::Sgb, equality::SGB, equality::STEPS));
    all.push(of("library", Kind::Library, "a flat grid", 8));
    all
}

fn library(dir: &Path, config: &str, steps: usize, observers: usize, stop: Option<usize>, log: &mut dyn FnMut(&str)) -> Result<(), String> {
    use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let mut g = Z4cGrid::new(13, 0.5, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| ([1.0 + 1e-3 * (-(x[0] * x[0] + x[1] * x[1])).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let mut s = Simulation::new(Box::new(CpuZ4c::new(g, Default::default(), Integrator::Rk4, 0.05)), steps as f64 * 0.125, 0.25);
    for _ in 0..observers {
        s.observe(Box::new(ConstraintNorms::new(1.5)));
    }
    let path = equality::checkpoint_path(dir);
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    let mut cfg = CheckpointConfig::new(path, 1e9, config);
    cfg.meta = vec![1.0, 2.5];
    let made = s.checkpoint(cfg, log).map(|_| ());
    made.map_err(|e| e.to_string())?;
    let meta = s.resumed_meta().map(<[f64]>::to_vec);
    log(&format!("meta {meta:?}, {} steps of {}", s.steps(), s.dt()));
    let ended = s.run_until(&mut *log, stop).map_err(|e| e.to_string())?;
    log(&format!("ended: {ended}"));
    Ok(())
}

/// Run in `dir`; the log and the error, if any, go to `log.txt`.
fn run(kind: Kind, text: &str, dir: &Path, from: Option<&Path>, stop: Option<usize>) {
    std::fs::create_dir_all(dir).unwrap();
    let mut log: Vec<String> = Vec::new();
    let attrs = [("format", "3"), ("version", "0.0.0"), ("git_commit", "none"), ("run_file", text)];
    let mut say = |l: &str| log.push(l.to_string());
    let done = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| match kind {
        Kind::File => parse(text).map_err(|e| e.to_string()).and_then(|rf| {
            let opts = RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop).branch_from(from.map(Path::to_path_buf));
            run_with(&rf, NAME, dir, &attrs, &opts, &mut say).map_err(|e| format!("{e} ({})", variant(&e)))
        }),
        Kind::Gh => gh::run::run_until(text, NAME, dir, &attrs, None, 1e9, stop, &mut say).map_err(|e| e.to_string()),
        Kind::Sgb => sgb::run::run_until(text, NAME, dir, &attrs, None, 1e9, stop, &mut say).map_err(|e| e.to_string()),
        Kind::Library => {
            let word = |k: &str, d: usize| text.split_whitespace().find_map(|w| w.strip_prefix(k)).map_or(d, |v| v.parse().unwrap());
            library(dir, text, word("steps=", 8), word("observers=", 1), stop, &mut say)
        }
    }));
    match done {
        Ok(Ok(())) => {}
        Ok(Err(e)) => log.push(format!("ERROR {e}")),
        Err(_) => log.push("PANIC".into()),
    }
    std::fs::write(dir.join("log.txt"), log.join("\n") + "\n").unwrap();
}

/// The kind of an error, as its `Debug` form names it.
fn variant(e: &numerical_relativity::Error) -> String {
    format!("{e:?}").chars().take_while(|c| c.is_alphanumeric()).collect()
}

/// `text` with the key at `path` set.
fn with(text: &str, path: &[&str], v: impl Into<toml::Value>) -> String {
    let mut t: toml::Value = toml::Value::Table(text.parse().unwrap());
    let (last, tables) = path.split_last().unwrap();
    let mut at = &mut t;
    for k in tables {
        at = match k.parse::<usize>() {
            Ok(i) => at.get_mut(i).unwrap(),
            Err(_) => at.as_table_mut().unwrap().entry(*k).or_insert_with(|| toml::Value::Table(Default::default())),
        };
    }
    at.as_table_mut().unwrap().insert(last.to_string(), v.into());
    toml::to_string(&t).unwrap()
}

fn copy(from: &Path, to: &Path) {
    std::fs::create_dir_all(to.parent().unwrap()).unwrap();
    std::fs::copy(from, to).unwrap_or_else(|e| panic!("{} -> {}: {e}", from.display(), to.display()));
}

/// Go on to the end in `dir`, and leave the checkpoint of the last step there.
fn to_the_end(c: &Case, text: &str, dir: &Path) {
    if c.kind == Kind::File {
        return run(c.kind, text, dir, None, None);
    }
    run(c.kind, text, dir, None, Some(c.steps));
    let ck = equality::checkpoint_path(dir);
    let kept = std::fs::read(&ck).unwrap();
    std::fs::rename(dir.join("log.txt"), dir.join("log_to_the_last_step.txt")).unwrap();
    run(c.kind, text, dir, None, None);
    std::fs::write(&ck, kept).unwrap();
}

fn make(out: &Path, checkpoints: Option<&Path>) {
    let ck = equality::checkpoint_path;
    let stop = 2;
    let all = cases();
    for c in &all {
        println!("{}", c.name);
        let dir = |what: &str| out.join(c.name).join(what);
        let stopped = checkpoints.unwrap_or(out).join(c.name).join("stopped");
        if checkpoints.is_none() {
            to_the_end(c, &c.text, &dir("straight"));
            run(c.kind, &c.text, &stopped, None, Some(stop));
        }
        // the same run goes on
        copy(&ck(&stopped), &ck(&dir("resumed")));
        to_the_end(c, &c.text, &dir("resumed"));
        // twice stopped
        copy(&ck(&stopped), &ck(&dir("resumed_twice")));
        run(c.kind, &c.text, &dir("resumed_twice"), None, Some(stop + 1));
        std::fs::rename(dir("resumed_twice").join("log.txt"), dir("resumed_twice").join("log_first.txt")).unwrap();
        to_the_end(c, &c.text, &dir("resumed_twice"));
        // gh: the checkpoint of a run begun with the other outer edge, which the file does not give
        if c.kind == Kind::Gh {
            let mut other = checkpoint::read(&ck(&stopped), &|_| true).unwrap();
            let id = other.header.get_mut("identity").and_then(|i| i.as_table_mut()).unwrap();
            let edge = if id.get("boundary").and_then(|b| b.as_str()) == Some("fixed") { "radiative" } else { "fixed" };
            id.insert("boundary".into(), edge.into());
            let d = dir("resumed_other_edge");
            std::fs::create_dir_all(ck(&d).parent().unwrap()).unwrap();
            checkpoint::save(&other, &ck(&d)).unwrap();
            to_the_end(c, &c.text, &d);
        }
        // branches: the same numerics, another time step, another observer, a later end; and one that is started again
        if c.kind == Kind::File {
            let t_end = c.text.parse::<toml::Table>().unwrap()["evolution"]["t_end"].as_float().unwrap();
            let variants = [
                ("branched", c.text.clone()),
                ("branched_courant", with(&c.text, &["evolution", "courant"], 0.2)),
                ("branched_observer", with(&c.text, &["observe", "0", "every"], 0.15)),
                ("branched_later_end", with(&c.text, &["evolution", "t_end"], 1.5 * t_end)),
                ("branched_too_early", with(&c.text, &["evolution", "t_end"], 0.01 * t_end)),
                ("branched_other_state", with(&c.text, &["grid", "points"], 33)),
            ];
            for (what, text) in &variants[..if c.branches { 6 } else { 1 }] {
                // (the two that say something about the rest of a run go to the end)
                let stop = if ["branched", "branched_courant"].contains(what) { None } else { Some(3) };
                run(c.kind, text, &dir(what), Some(&ck(&stopped)), stop);
            }
            let text = &variants[1].1;
            if c.branches {
                let d = dir("branched_stopped_resumed");
                run(c.kind, text, &d, Some(&ck(&stopped)), Some(1));
                std::fs::rename(d.join("log.txt"), d.join("log_first.txt")).unwrap();
                // (its own checkpoint, not the other's again)
                run(c.kind, text, &d, Some(&ck(&stopped)), Some(3));
            }
            run(c.kind, &c.text, &dir("from_nothing"), Some(&out.join("no.ckpt")), None);
        }
        // refusals: another run file, another system, damaged files
        let other = match c.kind {
            Kind::Library => "another configuration".to_string(),
            _ => with(&c.text, &["evolution", "t_end"], 7.0),
        };
        copy(&ck(&stopped), &ck(&dir("other_file")));
        run(c.kind, &other, &dir("other_file"), None, None);
        if c.kind == Kind::Library {
            for (what, text) in [("other_steps", "a flat grid steps=6"), ("more_observers", "a flat grid observers=2"), ("fewer_observers", "a flat grid observers=0")] {
                // (written with the text it is read with, so that only the number differs)
                let mut same = checkpoint::read(&ck(&stopped), &|_| true).unwrap();
                same.header.get_mut("identity").unwrap().as_table_mut().unwrap().insert("config".into(), text.into());
                std::fs::create_dir_all(ck(&dir(what)).parent().unwrap()).unwrap();
                checkpoint::save(&same, &ck(&dir(what))).unwrap();
                run(c.kind, text, &dir(what), None, None);
            }
        }
        for from in ["hole", "star_mc", "cosmology", "gh", "library"].into_iter().filter(|f| *f != c.name) {
            let theirs = ck(&checkpoints.unwrap_or(out).join(from).join("stopped"));
            // (without another OUT the later ones are not there yet: the crossed runs have them all)
            if theirs.exists() {
                let d = dir(&format!("checkpoint_of_{from}"));
                copy(&theirs, &ck(&d));
                run(c.kind, &c.text, &d, None, None);
            }
        }
        for (what, prev, bytes) in [("damaged_with_prev", true, 400usize), ("cut_at_the_start_with_prev", true, 5), ("only_prev", true, 0), ("damaged", false, 400)] {
            let d = ck(&dir(what));
            std::fs::create_dir_all(d.parent().unwrap()).unwrap();
            if prev {
                copy(&ck(&stopped), &checkpoint::prev_path(&d));
            }
            if bytes > 0 {
                std::fs::write(&d, &std::fs::read(ck(&stopped)).unwrap()[..bytes]).unwrap();
            }
            run(c.kind, &c.text, &dir(what), None, Some(stop + 1));
        }
        // a run that kept its last checkpoint (or whose end was not written) has nothing left to do
        let d = dir("nothing_left");
        let last = ck(&dir("resumed"));
        if last.exists() {
            copy(&last, &ck(&d));
            run(c.kind, &c.text, &d, None, None);
        }
    }
}

/// A line of a log without its times on the clock and the folders' names.
fn line(l: &str, dirs: &[&Path]) -> String {
    let mut l = l.to_string();
    for d in dirs {
        l = l.replace(&format!("{}/", d.display()), "DIR/");
    }
    if let Some(i) = l.find("time per phase: ") {
        l.truncate(i);
    }
    let words: Vec<&str> = l.split(' ').collect();
    let seconds = |w: &str| w.trim_end_matches([',', ')', ';']) == "s";
    let cut = |i: usize| {
        let w = words[i];
        let n = w.trim_start_matches('(');
        if words.get(i + 1).is_some_and(|x| seconds(x)) && n.parse::<f64>().is_ok() { w.replace(n, "#") } else { w.to_string() }
    };
    (0..words.len()).map(cut).collect::<Vec<_>>().join(" ")
}

const ON_THE_CLOCK: [&str; 2] = ["resumed_by", "timing"];

fn attrs(o: &RunOutput, dirs: &[&Path]) -> Vec<(String, String)> {
    let mut v: Vec<_> = o.attrs().filter(|(k, _)| !ON_THE_CLOCK.contains(k)).map(|(k, v)| (k.to_string(), line(v, dirs))).collect();
    // (how many times it was resumed, and at which times of the run)
    v.push(("resumed_by".into(), o.attr("resumed_by").map_or(String::new(), |r| r.split("; ").map(|e| e.split(" from t = ").last().unwrap()).collect::<Vec<_>>().join("; "))));
    v.sort();
    v
}

/// A header without the times on the clock (`sums`: with the checksums of files branched from).
fn header(h: &toml::Table, dirs: &[&Path], sums: bool) -> toml::Table {
    let mut out = toml::Table::new();
    for (k, v) in h {
        if k == "time_utc" || (k == "sha256" && !sums) {
            continue;
        }
        let v = match v {
            toml::Value::Table(t) => toml::Value::Table(header(t, dirs, sums || k == "inputs")),
            toml::Value::Array(a) => toml::Value::Array(a.iter().map(|x| x.as_table().map_or(x.clone(), |t| toml::Value::Table(header(t, dirs, sums)))).collect()),
            toml::Value::String(s) => toml::Value::String(line(s, dirs)),
            v => v.clone(),
        };
        out.insert(k.clone(), v);
    }
    out
}

fn rows(a: &RunOutput, b: &RunOutput, count: &mut usize) -> Vec<String> {
    let bits = |o: &RunOutput| o.all_series().map(|(n, s)| (n.to_string(), s.columns.clone(), s.rows.iter().map(|r| r.iter().map(|v| v.to_bits()).collect::<Vec<_>>()).collect::<Vec<_>>())).collect::<Vec<_>>();
    let (x, y) = (bits(a), bits(b));
    *count += x.iter().flat_map(|s| &s.2).map(Vec::len).sum::<usize>();
    if x == y { Vec::new() } else { vec!["the rows of the output differ".into()] }
}

fn state(a: &Checkpoint, b: &Checkpoint, count: &mut usize) -> Vec<String> {
    let names = |c: &Checkpoint| c.sections.iter().map(|s| (s.name.clone(), s.version)).collect::<Vec<_>>();
    if names(a) != names(b) {
        return vec![format!("other sections: {:?} and {:?}", names(a), names(b))];
    }
    let mut bad = Vec::new();
    for (x, y) in a.sections.iter().zip(&b.sections).filter(|(x, _)| x.name != "output") {
        let same = match (&x.payload, &y.payload) {
            (Payload::F64(p), Payload::F64(q)) => {
                *count += p.len();
                p.len() == q.len() && p.iter().zip(q.iter()).all(|(p, q)| p.to_bits() == q.to_bits())
            }
            (p, q) => p == q,
        };
        if !same {
            bad.push(format!("section {} differs", x.name));
        }
    }
    bad
}

struct Left {
    logs: Vec<(String, String)>,
    output: Option<RunOutput>,
    ck: Option<Checkpoint>,
}

fn left(d: &Path) -> Left {
    let mut logs: Vec<(String, String)> = std::fs::read_dir(d).unwrap().flatten().map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "txt")).map(|p| (p.file_name().unwrap().to_string_lossy().into_owned(), std::fs::read_to_string(&p).unwrap())).collect();
    logs.sort();
    Left { logs, output: RunOutput::read(&d.join(format!("{NAME}.h5"))).ok(), ck: checkpoint::read(&equality::checkpoint_path(d), &|_| true).ok() }
}

fn folders(d: &Path) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(d).unwrap().flatten().map(|e| e.path()).filter(|p| p.is_dir()).collect();
    v.sort();
    v
}

fn compare(a: &Path, b: &Path) -> bool {
    // (the longer name first: it may end in the other)
    let mut dirs = [a, b];
    dirs.sort_by_key(|d| std::cmp::Reverse(d.as_os_str().len()));
    let (mut runs, mut bad, mut numbers, mut refused, mut straight) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut lines: Vec<(PathBuf, String)> = Vec::new();
    for case in folders(a) {
        for d in folders(&case) {
            let what = d.strip_prefix(a).unwrap().to_path_buf();
            let e = b.join(&what);
            if !e.is_dir() {
                continue;
            }
            runs += 1;
            let (x, y) = (left(&d), left(&e));
            let mut differ = Vec::new();
            for ((n, p), (_, q)) in x.logs.iter().zip(&y.logs) {
                let clean = |t: &str| t.lines().map(|l| line(l, &dirs)).collect::<Vec<_>>();
                let (p, q) = (clean(p), clean(q));
                refused += usize::from(p.iter().any(|l| l.starts_with("ERROR")));
                if p != q {
                    let (only_a, only_b): (Vec<_>, Vec<_>) = (p.iter().filter(|l| !q.contains(l)).collect(), q.iter().filter(|l| !p.contains(l)).collect());
                    differ.push(format!("{n}:\n      A {only_a:?}\n      B {only_b:?}{}", if only_a.is_empty() && only_b.is_empty() { " (another order or number of lines)" } else { "" }));
                }
            }
            if x.logs.len() != y.logs.len() {
                differ.push("other logs".into());
            }
            match (&x.output, &y.output) {
                (Some(p), Some(q)) => {
                    differ.extend(rows(p, q, &mut numbers));
                    let (p, q) = (attrs(p, &dirs), attrs(q, &dirs));
                    if p != q {
                        differ.push(format!("attributes: {:?}", p.iter().filter(|k| !q.contains(k)).chain(q.iter().filter(|k| !p.contains(k))).map(|k| &k.0).collect::<Vec<_>>()));
                    }
                }
                (None, None) => {}
                _ => differ.push("an output in one of the two only".into()),
            }
            match (&x.ck, &y.ck) {
                (Some(p), Some(q)) => {
                    differ.extend(state(p, q, &mut numbers));
                    let sums = std::env::var_os("SAME_CHECKPOINTS").is_some();
                    let (h, i) = (header(&p.header, &dirs, sums), header(&q.header, &dirs, sums));
                    if h != i {
                        differ.push(format!("header:\n      A {h}\n      B {i}"));
                    }
                }
                (None, None) => {}
                _ => differ.push("a checkpoint in one of the two only".into()),
            }
            for l in differ {
                bad += 1;
                lines.push((what.clone(), l));
            }
        }
        // a resumed run is the straight one (of A, where B has none)
        let whole = left(&case.join("straight"));
        for base in [a, b] {
            for d in folders(&base.join(case.file_name().unwrap())) {
                let n = d.file_name().unwrap().to_string_lossy().into_owned();
                if !["resumed", "resumed_twice", "nothing_left", "branched"].contains(&n.as_str()) {
                    continue;
                }
                straight += 1;
                let r = left(&d);
                let mut differ = Vec::new();
                if let (Some(p), Some(q)) = (&whole.output, &r.output)
                    && n != "branched"
                {
                    differ.extend(rows(p, q, &mut numbers));
                }
                if let (Some(p), Some(q)) = (&whole.ck, &r.ck) {
                    // (the observers and the rest-mass budget of a branch hold only its own part)
                    differ.extend(state(p, q, &mut numbers).into_iter().filter(|l| n != "branched" || !(l.contains("observer/") || l.contains("budget"))));
                }
                for l in differ {
                    bad += 1;
                    lines.push((d.clone(), format!("not the straight run: {l}")));
                }
            }
        }
    }
    for (w, l) in &lines {
        println!("{}: {l}", w.display());
    }
    println!("{runs} runs compared ({refused} logs with a refusal), {straight} with the straight run; {numbers} numbers; {bad} differences");
    bad == 0 && runs > 0
}

fn main() -> ExitCode {
    let args: Vec<PathBuf> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    match args.iter().map(PathBuf::as_path).collect::<Vec<_>>()[..] {
        [c, out] if c == Path::new("make") => make(out, None),
        [c, out, checkpoints] if c == Path::new("make") => make(out, Some(checkpoints)),
        [c, a, b] if c == Path::new("compare") => return if compare(a, b) { ExitCode::SUCCESS } else { ExitCode::FAILURE },
        _ => {
            eprintln!("begin_runs make OUT [CHECKPOINTS] | begin_runs compare A B");
            return ExitCode::from(2);
        }
    }
    ExitCode::SUCCESS
}
