//! Checkpoints of earlier versions that every later one must continue. They stand in `solver/tests/fixtures/checkpoints/<version>/`: `NAME.toml`, the
//! run file; `NAME.ckpt.gz`, written once by that version and never again; `NAME.expected`, how the run ends. `tests/old_checkpoints.rs` continues them on the processor,
//! the GPU crate's `tests/old_checkpoints_on_the_card.rs` on a card.
//!
//! **What is compared.** Every run: its rows, those from before the stop bit by bit with the checkpoint's, the last of each series with the recorded one
//! within [`LIMIT`]. A run whose steps call no function of the system's mathematics library also ends with the recorded bits of the whole state. The others have
//! no `state` in their `.expected` but the reason, as `no_bits`: such a function may differ in the last bit on another computer.
//!
//! **Small files.** After the version has written a checkpoint, the numbers of its long arrays are rounded to [`BITS`] bits and the version writes it again; compressed, it takes a third of
//! the room. A later version sees a checkpoint like any other: the framing, the header and the sections are untouched.
//!
//! **A new version** adds a folder with run files of its own, or those of the version before with the present `defaults`. Then
//! `ROEMER_RECORD_CHECKPOINTS=new cargo test --release -p roemer-core --test old_checkpoints` writes the checkpoints that are missing and their
//! expected ends. It never writes a checkpoint that exists. When a release changes numbers on purpose, `ROEMER_RECORD_CHECKPOINTS=expected` records the ends
//! again, which belongs into the commit and the changelog line of that change.
#![allow(dead_code)]

use super::equality::{checkpoint_path, Ended, NAME};
use roemer_core::run::checkpoint::sha256::{hex, Sha256};
use roemer_core::run::checkpoint::{self, Payload, Section};
use roemer_core::run::output::RunOutput;
use roemer_core::run::runner::{run_with, RunOptions};
use roemer_core::spacetime::{gh, sgb};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

/// The largest difference of a number of the last rows, relative to the largest number of its column.
pub const LIMIT: f64 = 1e-9;
/// A smaller difference than this is round-off of numbers of order one: some columns are zero but for it.
pub const ROUND_OFF: f64 = 1e-14;

/// How many bits after the leading one the numbers of a stored array keep.
pub const BITS: u32 = 8;

/// Store the checkpoint at `from` as `to`, rounded and compressed.
pub fn store(from: &Path, to: &Path) {
    let mut ck = checkpoint::read(from, &|_| true).unwrap();
    for s in ck.sections.iter_mut().filter(|s| !s.name.starts_with("observer/")) {
        if let Payload::F64(v) = &mut s.payload
            && v.len() > 500
        {
            v.iter_mut().for_each(|v| *v = f64::from_bits(v.to_bits() & (!0 << (52 - BITS))));
        }
    }
    checkpoint::save(&ck, from).unwrap();
    let mut z = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::best());
    z.write_all(&std::fs::read(from).unwrap()).unwrap();
    std::fs::write(to, z.finish().unwrap()).unwrap();
    println!("written: {} ({} bytes)", to.display(), std::fs::metadata(to).unwrap().len());
}

/// The bytes of a stored checkpoint.
pub fn load(from: &Path) -> Vec<u8> {
    let mut b = Vec::new();
    let file = std::fs::File::open(from).unwrap_or_else(|e| panic!("{}: {e}", from.display()));
    flate2::read::GzDecoder::new(file).read_to_end(&mut b).unwrap();
    b
}

/// One checkpoint and its run file.
pub struct Old {
    /// `<version>/<name>`.
    pub name: String,
    pub text: String,
    /// The step that the checkpoint begins with.
    pub stop: usize,
    /// It was written by a run on this many cards; 0: on the processor.
    pub cards: usize,
    folder: PathBuf,
    file: String,
}

pub fn folder() -> PathBuf {
    let d = concat!(env!("CARGO_MANIFEST_DIR"), "/../solver/tests/fixtures/checkpoints");
    PathBuf::from(d)
}

/// The files of `folder()/<version>/` that end with `.ending`: their paths without it, sorted.
pub fn files(ending: &str) -> Vec<PathBuf> {
    let list = |d: &Path| std::fs::read_dir(d).unwrap().map(|e| e.unwrap().path()).collect::<Vec<_>>();
    let mut all: Vec<_> = list(&folder()).iter().filter(|d| d.is_dir()).flat_map(|d| list(d)).filter_map(|p| p.to_str().unwrap().strip_suffix(&format!(".{ending}")).map(PathBuf::from)).collect();
    all.sort();
    all
}

/// Every checkpoint that a run file belongs to.
pub fn all() -> Vec<Old> {
    let of = |p: PathBuf| {
        let folder = p.parent().unwrap().to_path_buf();
        let file = p.file_name().unwrap().to_str().unwrap().to_string();
        let text = std::fs::read_to_string(p.with_extension("toml")).unwrap();
        let number = |before: &str| text.lines().find_map(|l| l.strip_prefix(before)).map(|r| r.split_whitespace().next().unwrap().parse().unwrap());
        let stop = number("# stopped before step ").unwrap_or_else(|| panic!("{file}: no line `# stopped before step N`"));
        let cards = number("# written on ").unwrap_or(0);
        let text = text.replace("FOLDER", folder.to_str().unwrap());
        Old { name: format!("{}/{file}", folder.file_name().unwrap().to_str().unwrap()), text, stop, cards, folder, file }
    };
    files("toml").into_iter().map(of).collect()
}

/// The checkpoints without a run file: those of programs around one grid.
pub fn programs() -> Vec<Old> {
    let of = |p: PathBuf| {
        let folder = p.parent().unwrap().to_path_buf();
        let file = p.file_name().unwrap().to_str().unwrap().to_string();
        Old { name: format!("{}/{file}", folder.file_name().unwrap().to_str().unwrap()), text: String::new(), stop: 0, cards: 0, folder, file }
    };
    files("ckpt.gz").into_iter().filter(|p| !p.with_extension("toml").exists()).map(of).collect()
}

/// What `ROEMER_RECORD_CHECKPOINTS` asks for.
pub fn records(what: &str) -> bool {
    std::env::var("ROEMER_RECORD_CHECKPOINTS").is_ok_and(|v| v == what)
}

impl Old {
    pub fn path(&self, ending: &str) -> PathBuf {
        self.folder.join(format!("{}.{ending}", self.file))
    }

    /// Write the checkpoint, if there is none. `run` runs a text into a folder up to a step.
    pub fn write_if_missing(&self, dir: &Path, text: &str, run: impl Fn(&str, &Path, Option<usize>)) {
        let ck = self.path("ckpt.gz");
        if ck.exists() {
            return;
        }
        assert!(records("new"), "{} is missing: see {}", ck.display(), file!());
        run(text, dir, Some(self.stop));
        store(&checkpoint_path(dir), &ck);
    }

    /// Continue the run to its end in `dir`, an empty folder, and compare. `text`: the run file, with the device wanted.
    pub fn go_on(&self, dir: &Path, text: &str, run: impl Fn(&str, &Path, Option<usize>)) {
        let ck = checkpoint_path(dir);
        std::fs::create_dir_all(ck.parent().unwrap()).unwrap();
        std::fs::write(&ck, load(&self.path("ckpt.gz"))).unwrap();
        let saved = checkpoint::read(&ck, &|_| true).unwrap();
        let before = RunOutput::from_bytes(saved.section("output").unwrap().as_bytes().unwrap().to_vec()).unwrap();
        run(text, dir, None);
        let end = Ended::read(dir);
        assert_eq!(end.output.attr("result").map(|r| r.starts_with("completed")), Some(true), "{}: {:?}", self.name, end.output.attr("result"));
        assert!(end.output.attr("resumed_by").is_some(), "{}: the run began again", self.name);
        let mut last = Vec::new();
        for (series, s) in end.output.all_series() {
            let kept = &before.series(series).unwrap_or_else(|| panic!("{}: the checkpoint has no series {series}", self.name)).rows;
            let bits = |rows: &[Vec<f64>]| rows.iter().map(|r| r.iter().map(|v| v.to_bits()).collect::<Vec<_>>()).collect::<Vec<_>>();
            assert!(!kept.is_empty() && s.rows.len() > kept.len(), "{}: {series}: {} rows in the checkpoint, {} at the end", self.name, kept.len(), s.rows.len());
            assert_eq!(bits(kept), bits(&s.rows[..kept.len()]), "{}: {series}: the rows from before the stop are others", self.name);
            let largest = (0..s.columns.len()).map(|c| s.rows.iter().map(|r| r[c].abs()).filter(|v| v.is_finite()).fold(0.0, f64::max)).collect();
            last.push(Last { series: series.to_string(), row: s.rows.last().unwrap().clone(), largest });
        }
        self.compare(&last, &state_digest(&end.sections));
    }

    /// Compare the last rows and the state's digest with the recorded ones.
    pub fn compare(&self, last: &[Last], state: &str) {
        let path = self.path("expected");
        if records("expected") || (records("new") && !path.exists()) {
            self.record(last, state);
        }
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let expected: toml::Table = text.parse().unwrap();
        let rows = expected["last"].as_table().unwrap();
        assert_eq!(rows.keys().map(String::as_str).collect::<Vec<_>>(), sorted(last.iter().map(|l| l.series.as_str())), "{}: other series", self.name);
        let mut worst = 0.0f64;
        for l in last {
            let row: Vec<f64> = rows[&l.series].as_array().unwrap().iter().map(|v| v.as_float().unwrap()).collect();
            assert_eq!(row.len(), l.row.len(), "{}: {}: other columns", self.name, l.series);
            for (c, (now, then)) in l.row.iter().zip(&row).enumerate() {
                if now.to_bits() == then.to_bits() || (now.is_nan() && then.is_nan()) {
                    continue;
                }
                if (now - then).abs() <= ROUND_OFF {
                    continue;
                }
                let d = (now - then).abs() / l.largest[c];
                assert!(d <= LIMIT, "{}: {}, column {}: {now:e}, recorded {then:e}, a difference of {d:.1e}", self.name, l.series, c + 1);
                worst = worst.max(d);
            }
        }
        match expected.get("state").and_then(|v| v.as_str()) {
            Some(e) => assert_eq!(state, e, "{}: the state at the end has other bits", self.name),
            None => assert!(expected["no_bits"].as_str().is_some_and(|r| !r.is_empty()), "{}: neither `state` nor the reason `no_bits`", self.name),
        }
        println!("{}: continued; the last rows within {worst:.1e}; {}", self.name, if expected.contains_key("state") { "the state has the recorded bits" } else { "the state is not compared" });
    }

    fn record(&self, last: &[Last], state: &str) {
        // the reason why the bits are not compared stays
        let old: toml::Table = std::fs::read_to_string(self.path("expected")).ok().map(|t| t.parse().unwrap()).unwrap_or_default();
        let mut t = toml::Table::new();
        match old.get("no_bits") {
            Some(why) => t.insert("no_bits".into(), why.clone()),
            None => t.insert("state".into(), state.into()),
        };
        t.insert("last".into(), last.iter().map(|l| (l.series.clone(), toml::Value::from(l.row.clone()))).collect::<toml::Table>().into());
        std::fs::write(self.path("expected"), t.to_string()).unwrap();
        println!("recorded: {}", self.path("expected").display());
    }
}

/// `check` for each of `all`, `at_once` of them beside each other, the rest too when one fails; then fails with the names of those that did.
pub fn each(all: &[Old], at_once: usize, check: impl Fn(&Old) + Sync) {
    let next = AtomicUsize::new(0);
    let failed = Mutex::new(Vec::new());
    std::thread::scope(|s| {
        for _ in 0..at_once {
            s.spawn(|| {
                while let Some(o) = all.get(next.fetch_add(1, Ordering::Relaxed)) {
                    if std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| check(o))).is_err() {
                        failed.lock().unwrap().push(o.name.as_str());
                    }
                }
            });
        }
    });
    let failed = failed.into_inner().unwrap();
    assert!(!all.is_empty() && failed.is_empty(), "{} of {} old checkpoints: {failed:?} (each is explained above)", failed.len(), all.len());
}

/// The last row of a series, and the largest number of each column.
pub struct Last {
    pub series: String,
    pub row: Vec<f64>,
    pub largest: Vec<f64>,
}

fn sorted<'a>(names: impl Iterator<Item = &'a str>) -> Vec<&'a str> {
    let mut v: Vec<_> = names.collect();
    v.sort();
    v
}

/// The SHA-256 of all that is evolved: every section but the output and what observers keep, which hold measurements.
pub fn state_digest(sections: &[Section]) -> String {
    let mut h = Sha256::new();
    for s in sections.iter().filter(|s| s.name != "output" && !s.name.starts_with("observer/")) {
        h.update(s.name.as_bytes());
        match &s.payload {
            Payload::F64(v) => v.iter().for_each(|v| h.update(&v.to_bits().to_le_bytes())),
            Payload::Bytes(b) => h.update(b),
        }
    }
    hex(&h.finish())
}

/// Where runs are computed: on the processor, or on what these hold.
#[derive(Default)]
pub struct Devices {
    pub options: RunOptions,
    pub gh: Option<Arc<dyn gh::run::GhDevice>>,
    pub sgb: Option<Arc<dyn sgb::run::SgbDevice>>,
}

/// A run file run up to the step `stop` or to its end.
pub fn run(on: &Devices, text: &str, dir: &Path, stop: Option<usize>) {
    let options = on.options.clone().checkpoint_minutes(1e9).stop_after_steps(stop);
    let log = &mut |_: &str| {};
    if gh::runfile::is_gh(text) {
        gh::run::run(text, NAME, dir, &[], on.gh.clone(), &options, log).unwrap();
    } else if sgb::runfile::is_sgb(text) {
        sgb::run::run(text, NAME, dir, &[], on.sgb.clone(), &options, log).unwrap();
    } else {
        run_with(&roemer_core::run::runfile::parse(text).unwrap(), NAME, dir, &[], &options, log).unwrap();
    }
}
