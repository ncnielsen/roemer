//! What the readers of run files make of many files, one line per reading, to compare two versions of the program:
//!
//! ```text
//! run_file_readings OUT FILE_OR_FOLDER…
//! ```
//!
//! Every file is read as it is, and changed in one place at a time: each key left out, each key given a number of other
//! values, a key added that no table has, and each key of the other files added where it is missing. `OUT` holds for each
//! reading the file, the change and `ok` with a digest of every setting read, or `refused` with the message; for the unchanged
//! files the settings themselves.

use numerical_relativity::run::checkpoint::sha256::{hex, sha256};
use numerical_relativity::run::runfile::{self, InitialDataSpec, RunFile};
use numerical_relativity::run::runner;
use numerical_relativity::spacetime::{gh, sgb};
use rayon::prelude::*;
use std::collections::BTreeSet;
use std::fmt::Write;
use std::path::{Path, PathBuf};
use toml::{Table, Value};

/// Every setting of a run file, also those that its `Debug` form leaves out.
fn settings(rf: &RunFile) -> String {
    let (g, e, d) = (&rf.grid, &rf.evolution, &rf.device);
    let mut s = format!("{rf:?}\n");
    let _ = writeln!(s, "common_points {:?}; puncture_solver_given {}", g.common_points, rf.puncture_solver_given);
    let _ = writeln!(s, "gauge {:?} {:?} {:?}", rf.gauge.params, rf.gauge.pre_collapsed_lapse, rf.gauge.unused_eta);
    let _ = writeln!(s, "evolution {:?} {:?} {:?} {:?} {:?} {:?} {:?}", e.outer_edge, e.join_order, e.atmosphere, e.failed_recovery_given, e.prolongation, e.prolongation_given, e.keep_last_checkpoint);
    let _ = writeln!(s, "fluid {:?} {:?} {:?}", e.fluid_scheme, e.mhd, e.fluid_excision_lapse);
    let _ = writeln!(s, "device {d:?}");
    if let InitialDataSpec::Punctures(_, solver) = &rf.initial_data {
        let _ = writeln!(s, "solver {solver:?}");
    }
    let _ = writeln!(s, "imported {:?}", rf.initial_data.imported());
    if let InitialDataSpec::Other { table, .. } = &rf.initial_data {
        let _ = writeln!(s, "table {table:?}");
        if let Ok(Some(b)) = numerical_relativity::run::registry::Registry::builtin().initial_data_of(rf) {
            let _ = writeln!(s, "built {}", b.describe());
        }
    }
    if !rf.sections.is_empty()
        && let Ok(all) = numerical_relativity::run::registry::Registry::builtin().physics_of(rf)
    {
        for (name, p) in all {
            let _ = writeln!(s, "[{name}] {}", p.describe());
        }
    }
    s
}

/// Before the message of a file that is read and then refused by the checks that need the whole of it.
const CHECKED: &str = "(read) ";

fn read(text: &str) -> Result<String, String> {
    if gh::runfile::is_gh(text) {
        gh::runfile::parse(text).map(|r| format!("{r:?}\n"))
    } else if sgb::runfile::is_sgb(text) {
        sgb::runfile::parse(text).map(|r| format!("{r:?}\n"))
    } else {
        let r = runfile::parse(text).map_err(|e| e.to_string())?;
        // (and the checks of `roemer check` and of a run's start)
        runner::validate(&r).map_err(|e| format!("{CHECKED}{e}"))?;
        Ok(settings(&r))
    }
}

/// A place in a file: the names of tables, numbers in lists of tables, and the key.
type Place = Vec<String>;

fn places(t: &Table, at: &Place, out: &mut Vec<(Place, Value)>, tables: &mut Vec<Place>) {
    tables.push(at.clone());
    for (k, v) in t {
        let here = [&at[..], std::slice::from_ref(k)].concat();
        out.push((here.clone(), v.clone()));
        match v {
            Value::Table(b) => places(b, &here, out, tables),
            Value::Array(a) => a.iter().enumerate().filter_map(|(i, b)| Some((i, b.as_table()?))).for_each(|(i, b)| places(b, &[&here[..], &[i.to_string()]].concat(), out, tables)),
            _ => {}
        }
    }
}

fn table_at<'a>(t: &'a mut Table, at: &[String]) -> Option<&'a mut Table> {
    let Some((k, rest)) = at.split_first() else { return Some(t) };
    match t.get_mut(k)? {
        Value::Table(b) => table_at(b, rest),
        Value::Array(a) => {
            let (i, rest) = rest.split_first()?;
            table_at(a.get_mut(i.parse::<usize>().ok()?)?.as_table_mut()?, rest)
        }
        _ => None,
    }
}

fn changed(root: &Table, at: &Place, v: Option<&Value>) -> Option<String> {
    let mut t = root.clone();
    let (k, above) = at.split_last()?;
    let b = table_at(&mut t, above)?;
    match v {
        Some(v) => b.insert(k.clone(), v.clone()),
        None => b.remove(k),
    };
    toml::to_string(&t).ok()
}

/// A place with the numbers of list entries left out and the kind of the initial data or observer named.
fn general(root: &Table, at: &Place) -> String {
    let mut t = root.clone();
    let kind = |t: &Table| t.get("kind").and_then(|v| v.as_str()).unwrap_or_default().to_string();
    let which = match at.first().map(String::as_str) {
        Some("initial_data") => kind(t["initial_data"].as_table().unwrap()),
        Some("observe") if at.len() > 1 => table_at(&mut t, &at[..2]).map(|t| kind(t)).unwrap_or_default(),
        _ => String::new(),
    };
    format!("{which}:{}", at.iter().filter(|s| s.parse::<usize>().is_err()).cloned().collect::<Vec<_>>().join("."))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (out, given) = args.split_first().expect("OUT FILE_OR_FOLDER…");
    let mut files = Vec::new();
    fn walk(p: &Path, out: &mut Vec<PathBuf>) {
        if p.is_dir() {
            std::fs::read_dir(p).unwrap().flatten().for_each(|e| walk(&e.path(), out));
        } else if p.extension().is_some_and(|x| x == "toml") {
            out.push(p.to_path_buf());
        }
    }
    given.iter().for_each(|p| walk(Path::new(p), &mut files));
    files.sort();
    let texts: Vec<(String, String)> = files.iter().map(|f| (f.display().to_string(), std::fs::read_to_string(f).unwrap())).filter(|(_, t)| runfile::is_run_file(t)).collect();
    // every key of the files, to be added where it is missing: by table, one value each
    let mut keys = BTreeSet::new();
    let mut donors: Vec<(String, Place, Value)> = Vec::new();
    for (_, text) in &texts {
        let root: Table = text.parse().unwrap();
        let mut all = Vec::new();
        places(&root, &Vec::new(), &mut all, &mut Vec::new());
        for (at, v) in all {
            let name = general(&root, &at);
            if runfile::format_of(text) == Some(3) && keys.insert(name.clone()) {
                donors.push((name, at, v));
            }
        }
    }
    let others: Vec<(&str, Value)> = ["0", "1", "2", "17", "-1", "0.0", "0.5", "1.0", "-0.5", "1e6", "17.0", "nan", "inf", "true", "false", "\"no such word\"", "\"\"", "\"all\"", "[1.0, 2.0, 3.0]", "[1, 2, 3]", "[1.5, 1.9]", "[nan, 0.0, 0.0]", "[]", "[\"rho\"]", "{}", "[{}]"]
        .map(|v| (v, format!("v = {v}").parse::<Table>().unwrap()["v"].clone()))
        .to_vec();
    std::panic::set_hook(Box::new(|_| {}));
    let lines: Vec<String> = texts
        .par_iter()
        .map(|(name, text)| {
            let mut s = String::new();
            let mut line = |change: &str, text: &str, full: bool| {
                let r = match std::panic::catch_unwind(|| read(text)) {
                    Ok(Ok(v)) => format!("ok\t{}{}", hex(&sha256(v.as_bytes())), if full { format!("\t{}", v.replace('\n', " ¶ ")) } else { String::new() }),
                    Ok(Err(e)) => format!("refused\t{}", e.replace('\n', " ¶ ")),
                    Err(_) => "panic".into(),
                };
                let _ = writeln!(s, "{name}\t{change}\t{r}");
            };
            line("as it is", text, true);
            let root: Table = text.parse().unwrap();
            let (mut all, mut tables) = (Vec::new(), Vec::new());
            places(&root, &Vec::new(), &mut all, &mut tables);
            for (at, v) in &all {
                let key = at.join(".");
                if let Some(t) = changed(&root, at, None) {
                    line(&format!("without {key}"), &t, false);
                }
                for (w, o) in others.iter().filter(|(_, o)| o != v) {
                    if let Some(t) = changed(&root, at, Some(o)) {
                        line(&format!("{key} = {w}"), &t, false);
                    }
                }
            }
            for t in &tables {
                if let Some(t2) = changed(&root, &[&t[..], &["no_such_key".to_string()]].concat(), Some(&Value::Integer(1))) {
                    line(&format!("{} with no_such_key", t.join(".")), &t2, false);
                }
            }
            for (from, at, v) in &donors {
                if table_at(&mut root.clone(), &at[..at.len() - 1]).is_some_and(|t| !t.contains_key(at.last().unwrap()))
                    && let Some(t) = changed(&root, at, Some(v))
                {
                    line(&format!("with {} of {from}", at.join(".")), &t, false);
                }
            }
            s
        })
        .collect();
    std::fs::write(out, lines.concat()).unwrap();
    println!("{} files, {} readings", texts.len(), lines.iter().map(|l| l.lines().count()).sum::<usize>());
}
