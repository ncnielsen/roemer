//! Probe of the run layer: stop at a step, resume, compare with a straight run (output and kept checkpoint, bit for bit).
//! usage: probe-run-1 resume FILE.toml DIR [k1,k2,...|all] ; probe-run-1 run FILE.toml DIR NAME [stop] ; probe-run-1 parse FILE
use numerical_relativity as nr;
use nr::run::output::RunOutput;
use nr::run::runner::{RunOptions, run_with};
use nr::run::{checkpoint, runfile};
use std::path::{Path, PathBuf};

pub fn special(text: &str) -> Option<&'static str> {
    let t: toml::Table = text.parse().ok()?;
    let e = t.get("evolution")?.as_table()?;
    match e.get("formulation").and_then(|v| v.as_str()) {
        Some("gh") => Some("gh"),
        Some("sgb") => Some("sgb"),
        _ => None,
    }
}

pub fn go(text: &str, dir: &Path, name: &str, stop: Option<usize>, from: Option<PathBuf>, minutes: f64, log: &mut dyn FnMut(&str)) -> Result<(), String> {
    match special(text) {
        Some("gh") => nr::spacetime::gh::run::run_until(text, name, dir, &[], None, minutes, stop, log),
        Some("sgb") => nr::spacetime::sgb::run::run_until(text, name, dir, &[], None, minutes, stop, log),
        _ => {
            let rf = runfile::parse(text).map_err(|e| format!("parse: {e}"))?;
            let o = RunOptions::default().checkpoint_minutes(minutes).stop_after_steps(stop).branch_from(from);
            run_with(&rf, name, dir, &[], &o, |l| log(l)).map_err(|e| format!("{e}"))
        }
    }
}

/// differences of two outputs (series bit for bit; attributes except the ones of the wall clock)
pub fn diff_out(a: &RunOutput, b: &RunOutput) -> Vec<String> {
    let mut d = vec![];
    let names = |o: &RunOutput| o.all_series().map(|(n, _)| n.to_string()).collect::<Vec<_>>();
    if names(a) != names(b) {
        d.push(format!("series {:?} against {:?}", names(a), names(b)));
    }
    for (n, sa) in a.all_series() {
        let Some(sb) = b.series(n) else { continue };
        if sa.columns != sb.columns {
            d.push(format!("{n}: columns"));
        }
        if sa.rows.len() != sb.rows.len() {
            d.push(format!("{n}: {} rows against {}", sa.rows.len(), sb.rows.len()));
        }
        let mut k = 0;
        let mut worst: f64 = 0.0;
        let mut first = None;
        for (i, (x, y)) in sa.rows.iter().zip(&sb.rows).enumerate() {
            for (j, (u, v)) in x.iter().zip(y).enumerate() {
                if u.to_bits() != v.to_bits() && !(u.is_nan() && v.is_nan()) {
                    k += 1;
                    worst = worst.max((u - v).abs());
                    first.get_or_insert((i, sa.columns.get(j).cloned().unwrap_or_default(), *u, *v));
                }
            }
        }
        if k > 0 {
            d.push(format!("{n}: {k} values differ, worst {worst:e}, first {first:?}"));
        }
    }
    let attrs = |o: &RunOutput| o.attrs().map(|(k, v)| (k.to_string(), v.to_string())).collect::<std::collections::BTreeMap<_, _>>();
    let (x, y) = (attrs(a), attrs(b));
    for k in x.keys().chain(y.keys().filter(|k| !x.contains_key(*k))) {
        if x.get(k) != y.get(k) && k != "timing" && k != "resumed_by" {
            let c = |s: Option<&String>| s.map(|s| s.chars().take(90).collect::<String>());
            d.push(format!("attr {k}: {:?} | {:?}", c(x.get(k)), c(y.get(k))));
        }
    }
    d
}

pub fn diff_ck(a: &Path, b: &Path) -> Vec<String> {
    let known = |_: &str| true;
    let (Ok(x), Ok(y)) = (checkpoint::read(a, &known), checkpoint::read(b, &known)) else { return vec!["no kept checkpoint to compare".into()] };
    let mut d = vec![];
    for s in &x.sections {
        match y.section(&s.name) {
            None => d.push(format!("section {} missing", s.name)),
            Some(t) => {
                if s.name == "output" {
                    continue;
                }
                match (s.as_f64(), t.as_f64()) {
                    (Some(u), Some(v)) => {
                        let n = u.iter().zip(v).filter(|(p, q)| p.to_bits() != q.to_bits()).count();
                        if n > 0 || u.len() != v.len() {
                            let w = u.iter().zip(v).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
                            d.push(format!("section {}: {n} of {} differ ({} against {} values), worst {w:e}", s.name, u.len(), u.len(), v.len()));
                        }
                    }
                    _ => {
                        if s.as_bytes() != t.as_bytes() {
                            d.push(format!("section {}: bytes differ", s.name));
                        }
                    }
                }
            }
        }
    }
    for t in &y.sections {
        if x.section(&t.name).is_none() {
            d.push(format!("section {} only in the resumed run", t.name));
        }
    }
    d
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a[1].as_str() {
        "resume" => {
            let mut text = std::fs::read_to_string(&a[2]).unwrap();
            let gh = special(&text).is_some();
            if !gh && !text.contains("keep_last") && std::env::var("NOKEEP").is_err() {
                text.push_str("\n[checkpoint]\nkeep_last = true\n");
            }
            let base = PathBuf::from(&a[3]);
            let _ = std::fs::remove_dir_all(&base);
            let t0 = std::time::Instant::now();
            let sdir = base.join("straight");
            let mut n = 0usize;
            let mut lines = vec![];
            if let Err(e) = go(&text, &sdir, "r", None, None, 1e9, &mut |l| lines.push(l.to_string())) {
                println!("straight run failed: {e}");
                return;
            }
            let oa = RunOutput::read(&sdir.join("r.h5")).unwrap();
            println!("straight: {:.1} s, series {:?}", t0.elapsed().as_secs_f64(), oa.all_series().map(|(n, s)| format!("{n}:{}", s.rows.len())).collect::<Vec<_>>());
            let which = a.get(4).cloned().unwrap_or("all".into());
            let max: usize = std::env::var("MAX").ok().and_then(|v| v.parse().ok()).unwrap_or(12);
            let ks: Vec<usize> = if which == "all" { (0..max).collect() } else { which.split(',').map(|x| x.parse().unwrap()).collect() };
            let th2: Option<usize> = std::env::var("TH2").ok().and_then(|v| v.parse().ok());
            for k in ks {
                let dir = base.join(format!("k{k}"));
                let r1 = go(&text, &dir, "r", Some(k), None, 1e9, &mut |_| {});
                if let Err(e) = r1 {
                    println!("k={k}: stop: {e}");
                    continue;
                }
                let ck = dir.join("checkpoints/r.ckpt");
                if !ck.exists() {
                    println!("k={k}: no checkpoint left (run complete)");
                    if dir.join("r.h5").exists() { n += 1; }
                    if n > 1 { break; }
                    continue;
                }
                let mut l2 = vec![];
                let r2 = match th2 {
                    Some(t) => rayon::ThreadPoolBuilder::new().num_threads(t).build().unwrap().install(|| go(&text, &dir, "r", None, None, 1e9, &mut |_| {})),
                    None => go(&text, &dir, "r", None, None, 1e9, &mut |l| l2.push(l.to_string())),
                };
                if let Err(e) = r2 {
                    println!("k={k}: resume: {e}");
                    continue;
                }
                let ob = RunOutput::read(&dir.join("r.h5")).unwrap();
                let mut d = diff_out(&oa, &ob);
                d.extend(diff_ck(&sdir.join("checkpoints/r.ckpt"), &ck));
                println!("k={k}: {}", if d.is_empty() { "equal".to_string() } else { d.join("\n      ") });
                if std::env::var("LOG").is_ok() { println!("   log: {l2:?}"); }
                let _ = std::fs::remove_dir_all(&dir);
            }
        }
        "run" => {
            let text = std::fs::read_to_string(&a[2]).unwrap();
            let stop = a.get(5).and_then(|v| v.parse().ok());
            let min: f64 = std::env::var("MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(1e9);
            let from = std::env::var("FROM").ok().map(PathBuf::from);
            let r = go(&text, Path::new(&a[3]), &a[4], stop, from, min, &mut |l| println!("| {l}"));
            println!("{r:?}");
        }
        "diff" => {
            let (x, y) = (RunOutput::read(Path::new(&a[2])).unwrap(), RunOutput::read(Path::new(&a[3])).unwrap());
            let d = diff_out(&x, &y);
            println!("{}", if d.is_empty() { "equal".into() } else { d.join("\n") });
        }
        "ckdiff" => println!("{:?}", diff_ck(Path::new(&a[2]), Path::new(&a[3]))),
        "show" => {
            let x = RunOutput::read(Path::new(&a[2])).unwrap();
            for (k, v) in x.attrs() { println!("@{k} = {}", v.chars().take(200).collect::<String>().replace('\n', " / ")); }
            for (n, s) in x.all_series() { println!("{n} {:?}: {} rows", s.columns, s.rows.len()); if a.len() > 3 { for r in &s.rows { println!("   {r:?}"); } } }
        }
        "parse" => {
            let text = std::fs::read_to_string(&a[2]).unwrap();
            println!("{:?}", runfile::parse(&text).map(|_| "ok"));
        }
        _ => more::main(&a),
    }
}
mod more;
