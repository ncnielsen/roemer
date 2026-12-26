//! more probes: the real loop with a dummy system, changed run files on resume, branches, damaged checkpoints, speed.
use super::*;
use nr::run::checkpoint::{Checkpoint, Section};
use nr::run::system::{NanAtCheckpoint, Progress};
use nr::run::{Clock, Controller, DriveSpec, Env, Need, ObserveCx, Observer, ObserverSlot, Policy, Restore, SlotLayout, StepFailure, System, SystemKind, SystemView};
use std::time::Instant;

/// a writer that costs nothing, but whose bytes the compiler must produce
struct Seen;
impl std::io::Write for Seen {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> { std::hint::black_box(b); Ok(b.len()) }
    fn flush(&mut self) -> std::io::Result<()> { Ok(()) }
}
pub struct Dummy { pub x: Vec<f64> }
impl System for Dummy {
    fn kind(&self) -> SystemKind { SystemKind::Ext("dummy") }
    fn policy(&self) -> Policy { Policy { nan_at_checkpoint: NanAtCheckpoint::Skip, progress: Progress::Runner(1_000_000_000), timing: false, scan_observers: false, finish: true, closing_lines: false } }
    fn sync(&mut self, _s: usize, _f: bool, _n: Need) -> Result<(), String> { Ok(()) }
    fn quick_finite(&self) -> bool { true }
    fn non_finite(&self) -> Option<String> { None }
    fn save(&mut self) -> Result<Vec<Section>, String> { Ok(vec![Section::f64("x", 1, self.x.clone())]) }
    fn restore(&mut self, ck: &Checkpoint, _m: Restore) -> nr::Result<()> { self.x = ck.section("x").unwrap().as_f64().unwrap().to_vec(); Ok(()) }
    fn view(&self) -> SystemView<'_> { SystemView::Ext(self) }
    fn step(&mut self, _env: &mut Env) -> Result<(), StepFailure> { self.x[0] += 1.0; Ok(()) }
}
struct Ob { cols: usize }
impl Observer for Ob {
    fn observe(&mut self, cx: &mut ObserveCx) -> nr::Result<Option<Vec<f64>>> {
        let mut v = vec![cx.t, cx.s as f64];
        v.resize(self.cols, 0.5);
        Ok(Some(v))
    }
}
fn rss() -> f64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap();
    s.lines().find(|l| l.starts_with("VmRSS")).and_then(|l| l.split_whitespace().nth(1)).unwrap().parse::<f64>().unwrap() / 1024.0
}
fn apply(text: &str, old: &str, new: &str) -> Option<String> {
    let u = |s: &str| s.replace("\\n", "\n");
    let (old, new) = (u(old), u(new));
    if old.is_empty() { return Some(format!("{text}\n{new}\n")); }
    if !text.contains(&old) { return None; }
    Some(text.replacen(&old, &new, 1))
}
fn short(s: &str, n: usize) -> String { s.replace('\n', " / ").chars().take(n).collect() }
fn copy_dir(a: &Path, b: &Path) {
    std::fs::create_dir_all(b).unwrap();
    for e in std::fs::read_dir(a).unwrap() {
        let e = e.unwrap();
        if e.path().is_dir() { copy_dir(&e.path(), &b.join(e.file_name())) } else { std::fs::copy(e.path(), b.join(e.file_name())).unwrap(); }
    }
}
fn list(p: &str) -> Vec<Vec<String>> {
    std::fs::read_to_string(p).unwrap().lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| l.split('\t').map(String::from).collect()).collect()
}

pub fn main(a: &[String]) {
    match a[1].as_str() {
        // sched EVERY DT STEPS COLS DIR : the real loop with a dummy system
        "sched" => {
            let (every, dt, steps, cols): (f64, f64, usize, usize) = (a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap());
            let dir = PathBuf::from(&a[6]);
            let mut sys = Dummy { x: vec![0.0; 8] };
            let clock = Clock { t0: 0.0, dt, first: 0, steps };
            let mut slots = vec![ObserverSlot { kind: "ob".into(), series: "ob".into(), every, next: 0.0, layout: SlotLayout::Next, obs: Box::new(Ob { cols }) }];
            let mut log = |_: &str| {};
            let mut env = Env::new("d", Some(dir.clone()), clock, &mut log);
            let names: Vec<String> = (0..cols).map(|i| match i { 0 => "t".into(), 1 => "s".into(), i => format!("c{i}") }).collect();
            env.out.declare("ob", &names.iter().map(|s| s.as_str()).collect::<Vec<_>>());
            let mut ctrls: Vec<Box<dyn Controller<Dummy>>> = vec![];
            let m0 = rss();
            let t0 = Instant::now();
            let r = nr::run::drive(&mut sys, &mut slots, &mut ctrls, &mut env, &DriveSpec { checkpoint: None, stop_after: None, output: None, t_end: steps as f64 * dt });
            let el = t0.elapsed().as_secs_f64();
            let rows = &env.out.series("ob").unwrap().rows;
            if let Ok(f) = std::env::var("RAW") { std::fs::write(f, rows.iter().map(|r| format!("{} {}\n", r[0], r[1])).collect::<String>()).unwrap(); }
            let per = (every / dt).round() as i64;
            let odd: Vec<(usize, f64, f64)> = rows.windows(2).enumerate().filter(|(_, w)| (w[1][1] - w[0][1]) as i64 != per).map(|(i, w)| (i, w[0][0], w[1][0])).collect();
            println!("every {every} dt {dt} steps {steps}: {r:?}, {} rows (a whole schedule has {}), {} odd intervals, first {:?}, last {:?}; {el:.2} s, memory {m0:.0} -> {:.0} MB", rows.len(), steps as i64 / per + 1, odd.len(), odd.first(), odd.last(), rss());
            if a.len() > 7 {
                let t0 = Instant::now();
                let b = env.out.to_bytes().unwrap();
                let t1 = t0.elapsed().as_secs_f64();
                std::fs::create_dir_all(&dir).unwrap();
                let t0 = Instant::now();
                env.out.write(&dir.join("d.h5")).unwrap();
                println!("  to_bytes {:.1} MB in {t1:.2} s; write {:.2} s; memory {:.0} MB", b.len() as f64 / 1e6, t0.elapsed().as_secs_f64(), rss());
                let raw = rows.len() * cols * 8;
                println!("  raw numbers {:.1} MB", raw as f64 / 1e6);
            }
        }
        // mutate FILE DIR STOP LIST : resume with a changed run file
        "mutate" | "branch" => {
            let br = a[1] == "branch";
            let text = std::fs::read_to_string(&a[2]).unwrap();
            let base = PathBuf::from(&a[3]);
            let _ = std::fs::remove_dir_all(&base);
            let k: usize = a[4].parse().unwrap();
            go(&text, &base.join("s"), "r", None, None, 1e9, &mut |_| {}).unwrap();
            let oa = RunOutput::read(&base.join("s/r.h5")).unwrap();
            go(&text, &base.join("stop"), "r", Some(k), None, 1e9, &mut |_| {}).unwrap();
            let ck = base.join("stop/checkpoints/r.ckpt");
            assert!(ck.exists());
            for l in list(&a[5]) {
                let Some(new) = apply(&text, &l[1], &l[2]) else { println!("{}: NOT APPLIED", l[0]); continue };
                let d = base.join("m");
                let _ = std::fs::remove_dir_all(&d);
                let mut lines = vec![];
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    if br { go(&new, &d, "r", None, Some(ck.clone()), 1e9, &mut |l| lines.push(l.to_string())) } else {
                        copy_dir(&base.join("stop"), &d);
                        go(&new, &d, "r", None, None, 1e9, &mut |l| lines.push(l.to_string()))
                    }
                }));
                match r {
                    Err(_) => println!("{}: PANIC", l[0]),
                    Ok(Err(e)) => println!("{}: refused: {}", l[0], short(&e, 230)),
                    Ok(Ok(())) => {
                        let ob = RunOutput::read(&d.join("r.h5")).unwrap();
                        let dd = if br {
                            let t: f64 = ob.attr("branch_time").and_then(|v| v.parse().ok()).unwrap_or(f64::NAN);
                            let mut v = vec![];
                            for (n, s) in oa.all_series() {
                                let Some(sb) = ob.series(n) else { v.push(format!("{n} missing")); continue };
                                let after: Vec<_> = s.rows.iter().filter(|r| r[0] >= t - 1e-9).collect();
                                let same = after.len() == sb.rows.len() && after.iter().zip(&sb.rows).all(|(x, y)| x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits() || (p.is_nan() && q.is_nan())));
                                if !same { v.push(format!("{n}: {} rows after t = {t} against {}", after.len(), sb.rows.len())) }
                            }
                            v
                        } else { diff_out(&oa, &ob) };
                        println!("{}: ACCEPTED, against the straight run of the first file: {}", l[0], if dd.is_empty() { "equal".into() } else { short(&dd.join("; "), 260) });
                        if std::env::var("LOG").is_ok() { println!("   {}", short(&lines.join(" | "), 600)); }
                    }
                }
            }
        }
        // one LABEL BASE OLD NEW DIR : a changed run file from the start, compared with the unchanged one
        "one" => {
            let text = std::fs::read_to_string(&a[3]).unwrap();
            let Some(new) = apply(&text, &a[4], &a[5]) else { println!("{}: NOT APPLIED", a[2]); return };
            let dir = PathBuf::from(&a[6]);
            let stem = Path::new(&a[3]).file_stem().unwrap().to_string_lossy().to_string();
            let b = dir.join(format!("base_{stem}"));
            if !b.join("r.h5").exists() { go(&text, &b, "r", None, None, 1e9, &mut |_| {}).unwrap(); }
            let d = dir.join("one");
            let _ = std::fs::remove_dir_all(&d);
            let mut lines = vec![];
            std::panic::set_hook(Box::new(|_| {}));
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| go(&new, &d, "r", None, None, 1e9, &mut |l| lines.push(l.to_string()))));
            match r {
                Err(e) => println!("{}: PANIC {}", a[2], e.downcast_ref::<String>().cloned().or(e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default().chars().take(200).collect::<String>()),
                Ok(Err(e)) => println!("{}: refused: {}", a[2], short(&e, 210)),
                Ok(Ok(())) => {
                    let (x, y) = (RunOutput::read(&b.join("r.h5")).unwrap(), RunOutput::read(&d.join("r.h5")).unwrap());
                    let dd: Vec<String> = diff_out(&x, &y).into_iter().filter(|l| !l.starts_with("attr run_file") && !l.starts_with("attr config")).collect();
                    let warn: Vec<&String> = lines.iter().filter(|l| l.contains("warning") || l.contains("no effect")).collect();
                    println!("{}: runs, {}{}; result {:?}", a[2], if dd.is_empty() { "NO EFFECT (output equal bit for bit)".into() } else { short(&dd.join("; "), 170) }, if warn.is_empty() { String::new() } else { format!("; WARNS {}", short(warn[0], 120)) }, y.attr("result").map(|r| short(r, 80)));
                }
            }
        }
        // flip CKPT GOOD_PREV N DIR : every damaged file must be seen
        "flip" => {
            let (cur, prev) = (std::fs::read(&a[2]).unwrap(), std::fs::read(&a[3]).unwrap());
            let n: usize = a[4].parse().unwrap();
            let dir = PathBuf::from(&a[5]);
            std::fs::create_dir_all(&dir).unwrap();
            let p = dir.join("x.ckpt");
            std::fs::write(checkpoint::prev_path(&p), &prev).unwrap();
            let mut count = std::collections::BTreeMap::<String, usize>::new();
            let mut one = |b: &[u8], what: &str| {
                std::fs::write(&p, b).unwrap();
                let r = checkpoint::load(&p, &|_| true, &mut |_| {});
                if let (Err(e), "one bit flipped") = (&r, what) { let at = b.iter().zip(&cur).position(|(x, y)| x != y); println!("  byte {at:?}: {}", e.to_string().rsplit(": ").next().unwrap_or_default()); }
                let k = match r { Ok(Some((_, s))) => format!("{what}: read from {s:?}"), Ok(None) => format!("{what}: none"), Err(e) => format!("{what}: error {}", short(&e.to_string(), 60)) };
                *count.entry(k).or_default() += 1;
            };
            one(&cur, "whole");
            for i in 0..n {
                let at = if i < 400 { i.min(cur.len() - 1) } else if i < 800 { cur.len() - 1 - (i - 400).min(cur.len() - 1) } else { (i - 800) * (cur.len() - 1) / (n - 800).max(1) };
                let mut b = cur.clone();
                b[at] ^= 1 << (i % 8);
                one(&b, "one bit flipped");
                one(&cur[..at], "cut short");
            }
            let mut b = cur.clone();
            b.extend_from_slice(b"tail");
            one(&b, "four bytes added");
            println!("{} bytes: {count:#?}", cur.len());
        }
        // the library's Simulation: run_until twice on one object; resume with another step
        "sim" => {
            use nr::run::simulation::{CheckpointConfig, ConstraintNorms, CpuZ4c, Integrator, Simulation};
            use nr::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
            let dir = PathBuf::from(&a[2]);
            let _ = std::fs::remove_dir_all(&dir);
            let make = |t_end: f64, courant: f64| {
                let mut g = Z4cGrid::new(13, 0.5, Z4cBoundary::Sommerfeld);
                g.fill_from_adm(|x| ([1.0 + 0.01 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
                let mut s = Simulation::new(Box::new(CpuZ4c::new(g, nr::spacetime::z4c::Gauge::default(), Integrator::Rk4, 0.0)), t_end, courant);
                s.observe(Box::new(ConstraintNorms::new(1.5)));
                s
            };
            let state = |s: &Simulation| s.evolver().host().raw().to_vec();
            let far = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
            let mut lines: Vec<String> = vec![];
            let mut st = make(1.0, 0.25);
            st.run(|l| lines.push(l.into())).unwrap();
            println!("straight: {} steps of {}", st.steps(), st.dt());
            let mut tw = make(1.0, 0.25);
            let r1 = tw.run_until(|_| {}, Some(3));
            let r2 = tw.run_until(|l| lines.push(l.into()), None);
            println!("run_until(3) then to the end on one object: {r1:?} {r2:?}; largest difference from straight {:e}", far(&state(&st), &state(&tw)));
            for extra in 1..=4 {
                let mut lo = make(1.0 + 0.125 * extra as f64, 0.25);
                lo.run(|_| {}).unwrap();
                println!("   against a straight run of {} steps: {:e}", lo.steps(), far(&state(&lo), &state(&tw)));
            }
            let cfg = |p: &Path| CheckpointConfig::new(p.to_path_buf(), 1e9, "my configuration");
            let p = dir.join("s.ckpt");
            let mut x = make(1.0, 0.25);
            x.checkpoint(cfg(&p), &mut |_| {}).unwrap();
            x.run_until(|_| {}, Some(3)).unwrap();
            let mut y = make(1.0, 0.25);
            y.checkpoint(cfg(&p), &mut |l| println!("   {l}")).unwrap();
            y.run(|_| {}).unwrap();
            println!("stopped at 3, resumed in a new object: largest difference {:e}", far(&state(&st), &state(&y)));
            let mut x = make(1.0, 0.25);
            nr::run::simulation::remove_checkpoint(&p);
            x.checkpoint(cfg(&p), &mut |_| {}).unwrap();
            x.run_until(|_| {}, Some(3)).unwrap();
            let mut z = make(0.5, 0.125);
            let r = z.checkpoint(cfg(&p), &mut |l| println!("   {l}")).map(|_| ());
            println!("resume with half the step and the same number of steps ({} of {}): {r:?}", z.steps(), z.dt());
            if r.is_ok() {
                z.run(|_| {}).unwrap();
                let mut w = make(0.5, 0.125);
                w.run(|_| {}).unwrap();
                println!("   ends 'at t = 0.5'; largest difference from a straight run with that step: {:e}", far(&state(&z), &state(&w)));
            }
            let mut g15 = {
                let mut g = Z4cGrid::new(13, 0.25, Z4cBoundary::Sommerfeld);
                g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
                Simulation::new(Box::new(CpuZ4c::new(g, nr::spacetime::z4c::Gauge::default(), Integrator::Rk4, 0.0)), 0.5, 0.25)
            };
            g15.observe(Box::new(ConstraintNorms::new(1.5)));
            println!("resume on a grid of half the spacing: {:?}", g15.checkpoint(cfg(&p), &mut |_| {}).map(|_| ()));
        }
        // crc MB : the checksum alone
        "crc" => {
            let mb: usize = a[2].parse().unwrap();
            let b: Vec<u8> = (0..mb << 20).map(|i| (i * 2654435761usize >> 13) as u8).collect();
            for _ in 0..3 {
                let t0 = Instant::now();
                let x = std::hint::black_box(nr::run::checkpoint::crc32::crc32(&b));
                let t1 = t0.elapsed().as_secs_f64();
                let t0 = Instant::now();
                let y = std::hint::black_box(crc32fast::hash(&b));
                println!("{mb} MB: this program's crc32 {:.0} MB/s, crc32fast {:.0} MB/s, same value: {}", mb as f64 / t1, mb as f64 / t0.elapsed().as_secs_f64(), x == y);
            }
        }
        // synthetic wave files: even spacing, late rows after t = 5094.2, one missing row
        "mkwaves" => {
            let dir = PathBuf::from(&a[2]);
            std::fs::create_dir_all(&dir).unwrap();
            for (name, kind) in [("even", 0), ("late", 1), ("gap", 2)] {
                let mut o = RunOutput::new();
                let mut cols = vec!["t".to_string()];
                for m in -2..=2 { cols.push(format!("r100_l2m{m}_re")); cols.push(format!("r100_l2m{m}_im")); }
                o.declare("waves", &cols.iter().map(|s| s.as_str()).collect::<Vec<_>>());
                let n: usize = a[3].parse().unwrap();
                for k in 0..=n {
                    let mut t = k as f64 * 0.1;
                    if kind == 1 && k > n / 2 { t += 0.025 }
                    if kind == 2 && k == n / 2 { continue }
                    let am = 1e-4 * (1.0 - (-t / 200.0).exp());
                    let (s, c) = (0.1 * t).sin_cos();
                    let mut r = vec![0.0; 11];
                    (r[0], r[1], r[2], r[9], r[10]) = (t, am * c, am * s, am * c, -am * s);
                    o.push("waves", &r);
                }
                o.set_attr("psi4_vectors", "orthonormal");
                o.set_attr("result", "completed to t = 8000");
                o.write(&dir.join(format!("{name}.h5"))).unwrap();
            }
        }
        // a small LORENE star from a TOV solution of central density a[3]
        "lorene" => {
            let dir = PathBuf::from(&a[2]);
            std::fs::create_dir_all(&dir).unwrap();
            let tov = nr::hydro::fluid3d::Tov::solve(100.0, 2.0, a[3].parse().unwrap());
            let (n, h): (usize, f64) = (a[4].parse().unwrap(), a[5].parse().unwrap());
            let c = (n - 1) as f64 / 2.0;
            let pts: Vec<[f64; 3]> = (0..n * n * n).map(|p| [(p / (n * n)) as f64, ((p / n) % n) as f64, (p % n) as f64].map(|i| (i - c) * h)).collect();
            let pp = dir.join("points.bin");
            nr::initial_data::lorene::write_points(&pp, &pts).unwrap();
            nr::initial_data::lorene::RawValues::synthetic_tov(&pp, &tov).unwrap().write(&dir.join("values.bin")).unwrap();
        }
        "ckinfo" => {
            let c = checkpoint::read(Path::new(&a[2]), &|_| true).unwrap();
            println!("{}", c.header_text().unwrap().chars().take(3500).collect::<String>());
            for s in &c.sections { println!("  {} v{} {} bytes", s.name, s.version, s.as_f64().map_or_else(|| s.as_bytes().map_or(0, |b| b.len()), |v| 8 * v.len())); }
        }
        // ckspeed MB DIR
        "ckspeed" => {
            let mb: usize = a[2].parse().unwrap();
            let dir = PathBuf::from(&a[3]);
            std::fs::create_dir_all(&dir).unwrap();
            let v: Vec<f64> = (0..mb * 131072).map(|i| (i as f64).sqrt()).collect();
            let ck = Checkpoint { header: toml::Table::new(), sections: vec![Section::f64("x", 1, v)] };
            for _ in 0..3 {
                let t0 = Instant::now();
                ck.write_to(&mut Seen).unwrap();
                let t1 = t0.elapsed().as_secs_f64();
                let t0 = Instant::now();
                checkpoint::save(&ck, &dir.join("s.ckpt")).unwrap();
                let t2 = t0.elapsed().as_secs_f64();
                let t0 = Instant::now();
                checkpoint::load(&dir.join("s.ckpt"), &|_| true, &mut |_| {}).unwrap();
                println!("{mb} MB: write_to a sink {:.0} MB/s, save (with fsync) {:.0} MB/s, load {:.0} MB/s", mb as f64 / t1, mb as f64 / t2, mb as f64 / t0.elapsed().as_secs_f64());
            }
            let _ = std::fs::remove_dir_all(&dir);
        }
        _ => panic!("?"),
    }
}
