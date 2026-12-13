//! `nr-run`: run, check and convert numerical-relativity run files.
//!
//! ```text
//! nr-run run [--out DIR] FILE...     run each file (nonlinear and/or linear code); resumable:
//!                                    finished runs are skipped, interrupted ones continue
//!                                    from their checkpoint (DIR/checkpoints/)
//! nr-run check FILE...               parse every file and report grid, train and box;
//!                                    exits non-zero on any problem
//! nr-run convert FILE...             write FILE.toml (format 1) next to each older run file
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
//! output per run. With the cargo feature `pump`, also the spacetime-pumping study's format 1 (see
//! `numerical_relativity_pump::runfile`) and its older `key = value` form: results `<name>.csv` (time
//! series), `lin_<name>.csv` (linear partner), `summary.csv`, `ffi_summary.csv`, a copy of the run file and
//! `<name>.provenance.txt` (version, git commit, run file).
#[cfg(feature = "pump")]
use numerical_relativity_pump::phase_d::{run_spec, RunSpec};
#[cfg(feature = "pump")]
use numerical_relativity_pump::pump::Focus;
#[cfg(feature = "pump")]
use numerical_relativity_pump::runfile::{parse_any, to_toml};
use std::path::{Path, PathBuf};

/// The git commit this binary was built from (build.rs), for the outputs' provenance.
const GIT_COMMIT: &str = match option_env!("NR_GIT_COMMIT") {
    Some(c) => c,
    None => "unknown",
};

/// Without the `pump` feature a format-1 run file is refused with a hint.
#[cfg(not(feature = "pump"))]
enum RunSpec {}
use std::process::ExitCode;

fn usage() -> ExitCode {
    eprintln!("usage: nr-run run [--out DIR] FILE... | nr-run check FILE... | nr-run convert FILE... | nr-run testbed TEST [--rho 1,2,4] [--t-end 1000] [--every 10] [--ko 0] [--kappa1 0] [--gauge specified|puncture|puncture-ch] [--scheme z4c|ccz4|z4cc] [--out DIR]");
    ExitCode::from(2)
}

#[cfg(feature = "pump")]
fn read(path: &Path) -> Result<RunSpec, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    parse_any(&text).map_err(|e| format!("{}: {e}", path.display()))
}

#[cfg(not(feature = "pump"))]
fn read(path: &Path) -> Result<RunSpec, String> {
    std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Err(format!(
        "{}: not a format-2 run file (`format = 2`). Run files of the spacetime-pumping study (format 1) need nr-run built with the `pump` feature: cargo install nr-run --features pump",
        path.display()
    ))
}

fn name_of(path: &Path) -> String {
    path.file_stem().and_then(|s| s.to_str()).unwrap_or("run").to_string()
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first() else { return usage() };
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
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        if a == "--out" {
            match it.next() {
                Some(d) => out = PathBuf::from(d),
                None => return usage(),
            }
        } else {
            files.push(PathBuf::from(a));
        }
    }
    if files.is_empty() {
        return usage();
    }
    let _ = &files;
    // parse everything first: a bad file is found before hours of computing (review C5)
    let mut specs = Vec::new();
    let mut specs2: Vec<(PathBuf, String, numerical_relativity::runfile::RunFile)> = Vec::new();
    let mut bad = Vec::new();
    for f in &files {
        // format 2 (any evolution) is read by the package; format 1 by the pumping study
        if let Ok(text) = std::fs::read_to_string(f) {
            if numerical_relativity::runfile::is_format_2(&text) {
                match numerical_relativity::runfile::parse(&text) {
                    Ok(rf) => specs2.push((f.clone(), text, rf)),
                    Err(e) => bad.push(format!("{}: {e}", f.display())),
                }
                continue;
            }
        }
        match read(f) {
            Ok(s) => specs.push((f.clone(), s)),
            Err(e) => bad.push(e),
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
            #[cfg(feature = "pump")]
            for (f, s) in &specs {
                let (c, p) = (&s.cfg, &s.cfg.protocol);
                let ext = p.extent();
                println!(
                    "{}: n = {}, h = {:.4}, half = {}, t_end = {}, K = {}, A = {}, {:?}, focus {:?}, train extent {ext:.2}, ADM sphere {}, codes {}{}",
                    name_of(f), c.n(), c.spacing(), c.half, c.t_end, p.cycles, p.amplitude, p.polarisation, p.focus, c.adm_radius,
                    if s.nonlinear { "nonlinear " } else { "" }, if s.linear { "linear" } else { "" }
                );
                if p.focus == Focus::Emitter && ext > c.half {
                    bad.push(format!("{}: the train (extent {ext:.2}) does not fit the box (half {})", name_of(f), c.half));
                    eprintln!("{}", bad.last().unwrap());
                }
            }
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "convert" => {
            #[cfg(feature = "pump")]
            for (f, s) in &specs {
                let target = f.with_extension("toml");
                if let Err(e) = std::fs::write(&target, to_toml(s)) {
                    bad.push(format!("{}: {e}", target.display()));
                    eprintln!("{}", bad.last().unwrap());
                } else {
                    println!("{} -> {}", f.display(), target.display());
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
                let version = env!("CARGO_PKG_VERSION");
                let attrs = [("format", "2"), ("version", version), ("git_commit", GIT_COMMIT), ("run_file", text.as_str())];
                let opts = numerical_relativity::runner::RunOptions { star_gpu: Some(numerical_relativity_gpu::star_stepper), refined_gpu: Some(numerical_relativity_gpu::refined_stepper), ..Default::default() };
                if let Err(e) = numerical_relativity::runner::run_with(rf, &name, &out, &attrs, &opts, |l| println!("{l}")) {
                    println!("== {name} failed: {e}");
                    failed.push(name);
                }
            }
            #[cfg(feature = "pump")]
            for (f, s) in &specs {
                let name = name_of(f);
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run_spec(s, &out, &name, |l| println!("{l}"))));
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
    use numerical_relativity::waveforms::{extrapolate, mode_list, radiated, strain};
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
    let s = o.series(&series).ok_or(format!("{file}: no series '{series}'"))?;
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
    let times: Vec<f64> = s.rows.iter().map(|r| r[0]).collect();
    if times.len() < 8 {
        return Err("too few samples".into());
    }
    let dt = times[1] - times[0];
    // per radius and mode: the series (column 1 + 2 (k_r · modes + k_m))
    let col = |kr: usize, km: usize| 1 + 2 * (kr * modes.len() + km);
    let at = |kr: usize, km: usize| -> Vec<[f64; 2]> { s.rows.iter().map(|r| [r[col(kr, km)], r[col(kr, km) + 1]]).collect() };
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
    println!("{file}: series {series}, radii {radii:?}, l ≤ {l_max}, {} samples every {dt}, mass {mass}, ω₀ = {w0:.4}", times.len());
    for (kr, &rad) in radii.iter().enumerate() {
        let ra = numerical_relativity::waveforms::areal_radius(rad, mass);
        let rows: Vec<Vec<[f64; 2]>> = (0..times.len()).map(|t| (0..modes.len()).map(|km| { let v = s.rows[t][col(kr, km)..col(kr, km) + 2].to_vec(); [ra * v[0], ra * v[1]] }).collect()).collect();
        let (e, j) = radiated(&rows, l_max, dt, w0);
        println!("  r = {rad}: E_rad = {e:.6e}, J_z,rad = {j:.6e}");
    }
    if radii.len() <= order {
        println!("  (extrapolation needs more than {order} radii)");
        return Ok(());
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
    println!("  extrapolated (order {order}): E_rad = {e:.6e}, J_z,rad = {j:.6e}");
    if let Some(path) = out {
        let strains: Vec<Vec<[f64; 2]>> = ext.iter().map(|m| strain(m, dt, w0)).collect();
        let mut text = String::from("u");
        for (l, m) in &modes {
            text += &format!(",rpsi4_l{l}m{m}_re,rpsi4_l{l}m{m}_im,rh_l{l}m{m}_re,rh_l{l}m{m}_im");
        }
        text.push('\n');
        for t in 0..u.len() {
            text += &format!("{}", u[t]);
            for km in 0..modes.len() {
                let (p, h) = (ext[km][t], strains[km][t]);
                text += &format!(",{:e},{:e},{:e},{:e}", p[0], p[1], h[0], h[1]);
            }
            text.push('\n');
        }
        std::fs::write(&path, text).map_err(|e| format!("{path}: {e}"))?;
        println!("  wrote {path}");
    }
    Ok(())
}
