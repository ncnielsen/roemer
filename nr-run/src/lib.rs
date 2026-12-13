//! `nr-run`: run, check and convert numerical-relativity run files.
//!
//! ```text
//! nr-run run [--out DIR] [--prepare-ahead auto|always|never] FILE...
//!                                    run each file (nonlinear and/or linear code); resumable:
//!                                    finished runs are skipped, interrupted ones continue
//!                                    from their checkpoint (DIR/checkpoints/); while a plugin
//!                                    run evolves on the GPU, the next file's initial data are
//!                                    solved on the processor (auto; always: also beside CPU runs)
//! nr-run check FILE...               parse every file and report grid, train and box;
//!                                    exits non-zero on any problem
//! nr-run convert FILE...             write FILE.toml next to each run file a plugin converts (pump: format 0 → 1)
//! nr-run plugins                     list the study plugins built in
//! nr-run waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--out FILE.csv]
//!                                    Ψ₄ modes of a `waves` observer: radiated energy and J_z per radius,
//!                                    extrapolation to infinity, the strain; CSV of u, Re/Im of R ψ_lm
//!                                    and R h_lm at infinity
//! nr-run testbed TEST [options]      a standard "Apples with Apples" testbed: TEST is
//!                                    robust-stability, linear-wave, gauge-wave-A or
//!                                    shifted-gauge-wave-A (A = 0.01, 0.1, ...),
//!                                    gowdy-expanding or gowdy-collapsing; options --rho 1,2,4 --t-end 1000
//!                                    --every 10 --ko 0 --kappa1 0
//!                                    --gauge specified|puncture|puncture-ch [--scheme z4c|ccz4|z4cc] --out DIR
//! ```
//!
//! Run files: format 2 (any evolution the package can do, `numerical_relativity::runfile`), one HDF5
//! output per run. Other run files are read by study plugins (`numerical_relativity::plugin::StudyPlugin`),
//! compiled in: `nr-run` has each of the repository's plugins behind a cargo feature (`--features pump`: the
//! spacetime-pumping study's format 1 and its older `key = value` form), and any program can call
//! [`main_with`] with its own list.
pub use numerical_relativity::plugin::{Prepared, StudyPlugin};
use std::path::{Path, PathBuf};

/// The git commit this binary was built from (build.rs), for the outputs' provenance.
const GIT_COMMIT: &str = match option_env!("NR_GIT_COMMIT") {
    Some(c) => c,
    None => "unknown",
};

use std::process::ExitCode;

fn usage() -> ExitCode {
    eprintln!("usage: nr-run run [--out DIR] [--prepare-ahead auto|always|never] FILE... | nr-run check FILE... | nr-run convert FILE... | nr-run plugins | nr-run testbed TEST [--rho 1,2,4] [--t-end 1000] [--every 10] [--ko 0] [--kappa1 0] [--gauge specified|puncture|puncture-ch] [--scheme z4c|ccz4|z4cc] [--out DIR]");
    ExitCode::from(2)
}

fn name_of(path: &Path) -> String {
    path.file_stem().and_then(|s| s.to_str()).unwrap_or("run").to_string()
}

/// When `nr-run run` prepares the next plugin file's initial data while the current file evolves
/// (`--prepare-ahead`, roadmap 3w-a).
#[derive(Clone, Copy)]
enum Ahead {
    /// While the current run evolves on the GPU (the plugin's `evolves_on_gpu`): the default.
    Auto,
    /// Always, also beside a run on the processor (for tests; results are the same, only the timing differs).
    Always,
    /// Never: one file after another, as before 0.6.
    Never,
}

/// A plugin's `prepare` on its own thread, in a rayon pool as large as the caller's, so the parallel sums are split
/// as in the run that would otherwise solve the data itself (the same results; with one thread, bit for bit).
/// A pool that cannot be built means no preparation: the run then solves its data itself.
fn prepare_ahead(p: &dyn StudyPlugin, name: &str, text: &str, out: &Path, threads: usize) -> Option<Result<Prepared, String>> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().ok()?;
    pool.install(|| p.prepare(name, text, out))
}

/// The plugins `nr-run` itself is built with: one per enabled cargo feature.
pub fn builtin_plugins() -> Vec<&'static dyn StudyPlugin> {
    #[allow(unused_mut)]
    let mut p: Vec<&'static dyn StudyPlugin> = Vec::new();
    #[cfg(feature = "pump")]
    p.push(&numerical_relativity_pump::plugin::Pump);
    p
}

/// The whole program: `args` without the program name, and the study plugins it reads other run files with.
pub fn main_with(args: Vec<String>, plugins: &[&dyn StudyPlugin]) -> ExitCode {
    let Some(cmd) = args.first() else { return usage() };
    if cmd == "plugins" {
        if plugins.is_empty() {
            println!("no study plugins (nr-run is built with them as cargo features, e.g. --features pump)");
        }
        for p in plugins {
            println!("{}: {}", p.name(), p.about());
        }
        return ExitCode::SUCCESS;
    }
    if cmd == "testbed" {
        return testbed(&args[1..]);
    }
    if cmd == "waves" {
        return match waves(&args[1..]) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("nr-run waves: {e}");
                ExitCode::FAILURE
            }
        };
    }
    let mut out = PathBuf::from("results");
    let mut files = Vec::new();
    let mut ahead = Ahead::Auto;
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        if a == "--out" {
            match it.next() {
                Some(d) => out = PathBuf::from(d),
                None => return usage(),
            }
        } else if a == "--prepare-ahead" {
            ahead = match it.next().map(String::as_str) {
                Some("auto") => Ahead::Auto,
                Some("always") => Ahead::Always,
                Some("never") => Ahead::Never,
                _ => return usage(),
            };
        } else {
            files.push(PathBuf::from(a));
        }
    }
    if files.is_empty() {
        return usage();
    }
    // parse everything first: a bad file is found before hours of computing (review C5)
    let mut specs: Vec<(PathBuf, String, &dyn StudyPlugin)> = Vec::new();
    let mut specs2: Vec<(PathBuf, String, numerical_relativity::runfile::RunFile)> = Vec::new();
    let mut bad = Vec::new();
    for f in &files {
        // format 2 (any evolution) is read by the package; other formats by the first plugin that claims them
        let text = match std::fs::read_to_string(f) {
            Ok(t) => t,
            Err(e) => {
                bad.push(format!("{}: {e}", f.display()));
                continue;
            }
        };
        if numerical_relativity::runfile::is_format_2(&text) {
            match numerical_relativity::runfile::parse(&text) {
                Ok(rf) => specs2.push((f.clone(), text, rf)),
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else if let Some(p) = plugins.iter().find(|p| p.claims(&text)) {
            match p.check(&name_of(f), &text) {
                Ok(_) => specs.push((f.clone(), text, *p)),
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else {
            bad.push(format!(
                "{}: not a format-2 run file (`format = 2`), and no study plugin reads it{}",
                f.display(),
                if plugins.is_empty() {
                    ". Run files of the spacetime-pumping study (format 1) need nr-run built with the `pump` feature: cargo install nr-run --features pump"
                } else {
                    ""
                }
            ));
        }
    }
    for e in &bad {
        eprintln!("{e}");
    }
    match cmd.as_str() {
        "check" => {
            for (f, _, rf) in &specs2 {
                println!("{}: format 2: {}", name_of(f), numerical_relativity::runner::describe(rf));
                if let Err(e) = numerical_relativity::runner::validate(rf).and_then(|_| numerical_relativity::runner::build(rf).map(|_| ())) {
                    bad.push(format!("{}: {e}", name_of(f)));
                    eprintln!("{}", bad.last().unwrap());
                }
            }
            for (f, text, p) in &specs {
                // checked while reading; print the plugin's description
                if let Ok(d) = p.check(&name_of(f), text) {
                    println!("{}: {}: {d}", name_of(f), p.name());
                }
            }
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "convert" => {
            for (f, text, p) in &specs {
                let target = f.with_extension("toml");
                match p.convert(text) {
                    None => println!("{}: nothing to convert ({})", f.display(), p.name()),
                    Some(Err(e)) => {
                        bad.push(format!("{}: {e}", f.display()));
                        eprintln!("{}", bad.last().unwrap());
                    }
                    Some(Ok(new)) => {
                        if let Err(e) = std::fs::write(&target, new) {
                            bad.push(format!("{}: {e}", target.display()));
                            eprintln!("{}", bad.last().unwrap());
                        } else {
                            println!("{} -> {}", f.display(), target.display());
                        }
                    }
                }
            }
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "run" => {
            if !bad.is_empty() {
                eprintln!("nothing run: fix the files above first");
                return ExitCode::FAILURE;
            }
            let mut failed = Vec::new();
            for (f, text, rf) in &specs2 {
                let name = name_of(f);
                if let Err(e) = run_format_2(rf, text, &name, &out, |l| println!("{l}")) {
                    println!("== {name} failed: {e}");
                    failed.push(name);
                }
            }
            // plugin run files; while one evolves on the GPU, the next one's initial data are prepared on the
            // processor (roadmap 3w-a): one file ahead, so at most one extra state in memory
            let threads = rayon::current_num_threads();
            std::thread::scope(|scope| {
                let mut pending: Option<(usize, std::thread::ScopedJoinHandle<'_, Option<Result<Prepared, String>>>)> = None;
                for (i, (f, text, p)) in specs.iter().enumerate() {
                    let name = name_of(f);
                    let ready = match pending.take() {
                        Some((k, h)) if k == i => Some(h.join()),
                        _ => None,
                    };
                    let overlap = match ahead {
                        Ahead::Auto => p.evolves_on_gpu(text),
                        Ahead::Always => true,
                        Ahead::Never => false,
                    };
                    if let (true, Some((f2, text2, p2))) = (overlap, specs.get(i + 1)) {
                        let (name2, out) = (name_of(f2), &out);
                        println!("== {name2}: preparing its initial data while {name} evolves");
                        pending = Some((i + 1, scope.spawn(move || prepare_ahead(*p2, &name2, text2, out, threads))));
                    }
                    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| match ready {
                        None | Some(Ok(None)) => p.run(&name, text, &out, &mut |l| println!("{l}")),
                        Some(Ok(Some(Ok(d)))) => p.run_prepared(&name, text, &out, d, &mut |l| println!("{l}")),
                        Some(Ok(Some(Err(e)))) => Err(format!("preparing its initial data: {e}")),
                        Some(Err(_)) => Err("preparing its initial data: panic".to_string()),
                    }));
                    match r {
                        Ok(Ok(())) => {}
                        Ok(Err(e)) => {
                            println!("== {name} failed: {e}");
                            failed.push(name);
                        }
                        Err(_) => {
                            println!("== {name} failed (panic); continuing with the next file");
                            failed.push(name);
                        }
                    }
                }
            });
            if failed.is_empty() {
                ExitCode::SUCCESS
            } else {
                println!("== failed: {}", failed.join(", "));
                ExitCode::FAILURE
            }
        }
        _ => usage(),
    }
}

/// One format-2 run as `nr-run run` does it: `rf` parsed from `text`, written to `out/<name>.h5` (with the
/// version, git commit and run file as attributes), on the GPU when the file says so (the GPU steppers for stars
/// and refined hierarchies are supplied); resumes from a checkpoint in `out/checkpoints/` as the command does.
pub fn run_format_2(rf: &numerical_relativity::runfile::RunFile, text: &str, name: &str, out: &Path, log: impl FnMut(&str)) -> Result<(), String> {
    let version = env!("CARGO_PKG_VERSION");
    let attrs = [("format", "2"), ("version", version), ("git_commit", GIT_COMMIT), ("run_file", text)];
    let opts = numerical_relativity::runner::RunOptions { star_gpu: Some(numerical_relativity_gpu::star_stepper), refined_gpu: Some(numerical_relativity_gpu::refined_stepper), ..Default::default() };
    numerical_relativity::runner::run_with(rf, name, out, &attrs, &opts, log)
}

/// `nr-run testbed`: run one testbed at each ρ (one after another) and write
/// DIR/<test>_rho<ρ>.csv (atomically, at the end; `.partial` while running) and a
/// `.provenance.txt` with the settings.
fn testbed(args: &[String]) -> ExitCode {
    use numerical_relativity::testbeds::{run, Testbed, TestbedGauge, TestbedRow, TestbedRun};
    use std::io::Write;
    let Some(test) = args.first().and_then(|a| Testbed::parse(a)) else {
        eprintln!("unknown testbed; use robust-stability, linear-wave, gauge-wave-A, shifted-gauge-wave-A (e.g. 0.01), gowdy-expanding or gowdy-collapsing");
        return usage();
    };
    let (mut rhos, mut t_end, mut every, mut eps_ko, mut kappa1, mut out) = (vec![1usize, 2, 4], 1000.0, 10.0, 0.0, 0.0, PathBuf::from("results"));
    let mut gauge = TestbedGauge::Specified;
    let mut scheme = numerical_relativity::z4c::Scheme::Z4c;
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        let Some(v) = it.next() else { return usage() };
        let ok = match a.as_str() {
            "--rho" => v.split(',').map(|r| r.trim().parse::<usize>()).collect::<Result<Vec<_>, _>>().map(|r| rhos = r).is_ok(),
            "--t-end" => v.parse().map(|x| t_end = x).is_ok(),
            "--every" => v.parse().map(|x| every = x).is_ok(),
            "--ko" => v.parse().map(|x| eps_ko = x).is_ok(),
            "--kappa1" => v.parse().map(|x| kappa1 = x).is_ok(),
            "--gauge" => TestbedGauge::parse(v).map(|g| gauge = g).is_some(),
            "--scheme" => match v.as_str() {
                "z4c" => { scheme = numerical_relativity::z4c::Scheme::Z4c; true }
                "ccz4" => { scheme = numerical_relativity::z4c::Scheme::Ccz4; true }
                "z4cc" => { scheme = numerical_relativity::z4c::Scheme::Z4cc; true }
                _ => false,
            },
            "--out" => {
                out = PathBuf::from(v);
                true
            }
            _ => false,
        };
        if !ok {
            return usage();
        }
    }
    if let Err(e) = std::fs::create_dir_all(&out) {
        eprintln!("{}: {e}", out.display());
        return ExitCode::FAILURE;
    }
    let mut status = ExitCode::SUCCESS;
    for rho in rhos {
        // the scheme appears in the name only when it is not the default, so Z4c names are unchanged
        let sname = match scheme {
            numerical_relativity::z4c::Scheme::Z4c => String::new(),
            numerical_relativity::z4c::Scheme::Ccz4 => "_ccz4".into(),
            numerical_relativity::z4c::Scheme::Z4cc => "_z4cc".into(),
        };
        let name = format!("{}_{}{sname}_rho{rho}", test.name(), gauge.name());
        let r = TestbedRun { test, rho, t_end, every, eps_ko, kappa1, gauge, scheme };
        let partial = out.join(format!("{name}.csv.partial"));
        let mut f = match std::fs::File::create(&partial) {
            Ok(f) => std::io::BufWriter::new(f),
            Err(e) => {
                eprintln!("{}: {e}", partial.display());
                return ExitCode::FAILURE;
            }
        };
        let _ = writeln!(f, "{}", TestbedRow::HEADER);
        let start = std::time::Instant::now();
        let res = run(&r, |row| {
            let _ = writeln!(f, "{}", row.csv());
            let _ = f.flush();
            println!("{name}: t = {:>7.1}  H∞ {:.3e}  H2 {:.3e}  error {:.3e}  α ∈ [{:.6}, {:.6}]", row.t, row.hamiltonian_linf, row.hamiltonian_l2, row.error, row.alpha_min, row.alpha_max);
        });
        drop(f);
        let end = match res {
            Ok(()) => format!("completed to t = {t_end}"),
            Err(t) => {
                status = ExitCode::FAILURE;
                format!("crashed (non-finite state) at t = {t}")
            }
        };
        let secs = start.elapsed().as_secs_f64();
        println!("== {name}: {end} in {secs:.0} s");
        let _ = std::fs::rename(&partial, out.join(format!("{name}.csv")));
        let prov = format!(
            "nr-run {} (git {})\ntestbed {}\nrho {rho} (nx = {}, dx = 1/{}), dt = {} dx, ko {eps_ko}, kappa1 {kappa1}, gauge {}, scheme {scheme:?}\nt_end {t_end}, output every {every}\nresult: {end}, {secs:.0} s\n",
            env!("CARGO_PKG_VERSION"), GIT_COMMIT, test.name(), 50 * rho, 50 * rho, test.courant(), gauge.name()
        );
        let _ = std::fs::write(out.join(format!("{name}.provenance.txt")), prov);
    }
    status
}

/// `nr-run waves`: post-process the Ψ₄ modes of a `waves` observer (see `numerical_relativity::waveforms`).
fn waves(args: &[String]) -> Result<(), String> {
    use numerical_relativity::waveforms::{mode_list, strain};
    let mut file = None;
    let (mut mass, mut series, mut order, mut omega0, mut out) = (None, "waves".to_string(), 2usize, None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{a} needs a value"));
        match a.as_str() {
            "--mass" => mass = Some(val()?.parse::<f64>().map_err(|e| e.to_string())?),
            "--series" => series = val()?,
            "--order" => order = val()?.parse().map_err(|e: std::num::ParseIntError| e.to_string())?,
            "--omega0" => omega0 = Some(val()?.parse::<f64>().map_err(|e| e.to_string())?),
            "--out" => out = Some(val()?),
            f if file.is_none() => file = Some(f.to_string()),
            f => return Err(format!("unexpected argument {f}")),
        }
    }
    let file = file.ok_or("usage: nr-run waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--out FILE.csv]")?;
    let mass = mass.ok_or("--mass M (the total mass, for the areal radius and the retarded time) is required")?;
    let o = numerical_relativity::output::RunOutput::read(Path::new(&file))?;
    let a = analyse_waves(&o, &file, &series, mass, order, omega0, &mut |l| println!("{l}"))?;
    if let (Some(path), Some(x)) = (out, a.extrapolated.as_ref()) {
        let modes = mode_list(a.l_max);
        let strains: Vec<Vec<[f64; 2]>> = x.modes.iter().map(|m| strain(m, a.dt, a.omega0)).collect();
        let mut text = String::from("u");
        for (l, m) in &modes {
            text += &format!(",rpsi4_l{l}m{m}_re,rpsi4_l{l}m{m}_im,rh_l{l}m{m}_re,rh_l{l}m{m}_im");
        }
        text.push('\n');
        for t in 0..x.u.len() {
            text += &format!("{}", x.u[t]);
            for km in 0..modes.len() {
                let (p, h) = (x.modes[km][t], strains[km][t]);
                text += &format!(",{:e},{:e},{:e},{:e}", p[0], p[1], h[0], h[1]);
            }
            text.push('\n');
        }
        std::fs::write(&path, text).map_err(|e| format!("{path}: {e}"))?;
        println!("  wrote {path}");
    }
    Ok(())
}

/// The numbers of `nr-run waves` ([`analyse_waves`]).
#[derive(Clone, Debug)]
pub struct WavesAnalysis {
    /// The extraction radii (coordinate), in the order of the series' columns.
    pub radii: Vec<f64>,
    /// The largest l of the modes (they are in `waveforms::mode_list(l_max)` order).
    pub l_max: i64,
    /// The (even) sample interval after resampling.
    pub dt: f64,
    /// The fixed-frequency integration's cut-off ω₀ (given, or a quarter of the (2,2) frequency at the outer radius).
    pub omega0: f64,
    /// Radiated energy and J_z per radius (R ψ with the areal radius R), as `radii`.
    pub per_radius: Vec<(f64, f64)>,
    /// Extrapolated to infinity, when there are more radii than the order.
    pub extrapolated: Option<WavesExtrapolated>,
}

/// The waves at infinity of [`WavesAnalysis`].
#[derive(Clone, Debug)]
pub struct WavesExtrapolated {
    pub order: usize,
    pub energy: f64,
    pub jz: f64,
    /// Retarded times.
    pub u: Vec<f64>,
    /// R ψ_lm at infinity per mode (`mode_list` order), at `u`.
    pub modes: Vec<Vec<[f64; 2]>>,
}

/// The analysis of `nr-run waves FILE --mass M [--series S] [--order K] [--omega0 W]` on an output already read:
/// radiated energy and J_z per radius and extrapolated to infinity. `file` names the output in messages; `log`
/// receives the lines the command prints (the same text, in the same order).
pub fn analyse_waves(o: &numerical_relativity::output::RunOutput, file: &str, series: &str, mass: f64, order: usize, omega0: Option<f64>, log: &mut dyn FnMut(&str)) -> Result<WavesAnalysis, String> {
    use numerical_relativity::waveforms::{extrapolate, mode_list, radiated};
    let s = o.series(series).ok_or(format!("{file}: no series '{series}'"))?;
    // columns r<R>_l<l>m<m>_re / _im: the radii and l_max
    let mut radii: Vec<f64> = Vec::new();
    let mut l_max = 2i64;
    for c in &s.columns[1..] {
        let (rad, rest) = c[1..].split_once("_l").ok_or(format!("column {c}"))?;
        let rad: f64 = rad.parse().map_err(|_| format!("column {c}"))?;
        if !radii.contains(&rad) {
            radii.push(rad);
        }
        let l: i64 = rest.split('m').next().unwrap().parse().map_err(|_| format!("column {c}"))?;
        l_max = l_max.max(l);
    }
    let modes = mode_list(l_max);
    // the observers sample at the first step at or after each output time: uneven when the step does not divide
    // the interval; the time integrals need even samples
    let samples = numerical_relativity::waveforms::resample_even(&s.rows);
    if samples != s.rows {
        log(&format!("{file}: uneven sample times, resampled to an even grid (4-point Lagrange)"));
    }
    let times: Vec<f64> = samples.iter().map(|r| r[0]).collect();
    if times.len() < 8 {
        return Err("too few samples".into());
    }
    let dt = times[1] - times[0];
    // per radius and mode: the series (column 1 + 2 (k_r · modes + k_m))
    let col = |kr: usize, km: usize| 1 + 2 * (kr * modes.len() + km);
    let at = |kr: usize, km: usize| -> Vec<[f64; 2]> { samples.iter().map(|r| [r[col(kr, km)], r[col(kr, km) + 1]]).collect() };
    // ω₀: a quarter of the (2,2) mode's frequency at the outermost radius, unless given
    let k22 = modes.iter().position(|&(l, m)| l == 2 && m == 2).unwrap();
    let outer = radii.iter().enumerate().fold(0, |b, (k, r)| if *r > radii[b] { k } else { b });
    let w0 = omega0.unwrap_or_else(|| {
        let v = at(outer, k22);
        let phase: Vec<f64> = v.iter().map(|c| c[1].atan2(c[0])).collect();
        let mut turns = 0.0;
        for k in 1..phase.len() {
            let mut d = phase[k] - phase[k - 1];
            d -= (d / (2.0 * std::f64::consts::PI)).round() * 2.0 * std::f64::consts::PI;
            turns += d.abs();
        }
        (0.25 * turns / (times.last().unwrap() - times[0])).max(0.01)
    });
    log(&format!("{file}: series {series}, radii {radii:?}, l ≤ {l_max}, {} samples every {dt}, mass {mass}, ω₀ = {w0:.4}", times.len()));
    let mut per_radius = Vec::new();
    for (kr, &rad) in radii.iter().enumerate() {
        let ra = numerical_relativity::waveforms::areal_radius(rad, mass);
        let rows: Vec<Vec<[f64; 2]>> = (0..times.len()).map(|t| (0..modes.len()).map(|km| { let v = samples[t][col(kr, km)..col(kr, km) + 2].to_vec(); [ra * v[0], ra * v[1]] }).collect()).collect();
        let (e, j) = radiated(&rows, l_max, dt, w0);
        log(&format!("  r = {rad}: E_rad = {e:.6e}, J_z,rad = {j:.6e}"));
        per_radius.push((e, j));
    }
    let mut a = WavesAnalysis { radii: radii.clone(), l_max, dt, omega0: w0, per_radius, extrapolated: None };
    if radii.len() <= order {
        log(&format!("  (extrapolation needs more than {order} radii)"));
        return Ok(a);
    }
    let mut ext: Vec<Vec<[f64; 2]>> = Vec::new();
    let mut u = Vec::new();
    for km in 0..modes.len() {
        let per_r: Vec<Vec<[f64; 2]>> = (0..radii.len()).map(|kr| at(kr, km)).collect();
        let (uu, v) = extrapolate(&radii, &times, &per_r, mass, order);
        u = uu;
        ext.push(v);
    }
    let rows: Vec<Vec<[f64; 2]>> = (0..u.len()).map(|t| ext.iter().map(|m| m[t]).collect()).collect();
    let (e, j) = radiated(&rows, l_max, dt, w0);
    log(&format!("  extrapolated (order {order}): E_rad = {e:.6e}, J_z,rad = {j:.6e}"));
    a.extrapolated = Some(WavesExtrapolated { order, energy: e, jz: j, u, modes: ext });
    Ok(a)
}
