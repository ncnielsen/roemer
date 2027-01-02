//! `roemer cce RUN.h5`: the characteristic evolution of a run's `cce_worldtube` record, writing h, N and Ψ₄ at null
//! infinity per (l, m). Post-processing on the processor: the characteristic evolution works on one sphere's worth of
//! data per hypersurface (a few hundred angular points times a dozen radial ones), seconds to minutes for a binary, so
//! it needs no GPU.

use super::complex::C64;
use super::evolve::{mode_list, scri_modes, Cce, CceParams, ScriModes, StateFilter};
use super::memory::{balance_report, energy_flux_memory, BalanceReport, EARLY, LATE};
use super::worldtube::ModalWorldtube;
use crate::run::output::RunOutput;
use std::path::{Path, PathBuf};

/// Why a command of the `roemer` program ended without its result.
#[derive(Debug, Clone, PartialEq)]
pub enum Failed {
    /// Its arguments are not understood (`roemer`: exit code 2, with the command's usage).
    Arguments(String),
    /// Something in its work (exit code 1).
    Work(String),
}

impl std::fmt::Display for Failed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (Failed::Arguments(m) | Failed::Work(m)) = self;
        f.write_str(m)
    }
}

impl From<String> for Failed {
    fn from(m: String) -> Self {
        Failed::Work(m)
    }
}

impl From<&str> for Failed {
    fn from(m: &str) -> Self {
        Failed::Work(m.into())
    }
}

impl From<crate::Error> for Failed {
    fn from(e: crate::Error) -> Self {
        Failed::Work(e.into())
    }
}

/// A command's arguments: `option` takes an option and what gives its value (`Ok(false)`: not one of the command's).
/// Returns the only other argument, `what`, if it is given; a second one, an unknown option and a value that is
/// missing or wrong are refused by name.
pub fn arguments(args: &[String], what: &str, mut option: impl FnMut(&str, &mut dyn FnMut() -> Result<String, String>) -> Result<bool, String>) -> Result<Option<String>, Failed> {
    let mut file = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a.starts_with('-') {
            if !option(a, &mut || it.next().cloned().ok_or(format!("{a} needs a value"))).map_err(Failed::Arguments)? {
                return Err(Failed::Arguments(format!("unknown option '{a}'")));
            }
        } else if file.is_none() {
            file = Some(a.clone());
        } else {
            return Err(Failed::Arguments(format!("one {what} at a time: '{a}' is a second")));
        }
    }
    Ok(file)
}

/// The value `v` of the option `a` as a number.
pub fn number<T: std::str::FromStr<Err: std::fmt::Display>>(a: &str, v: String) -> Result<T, String> {
    v.trim().parse().map_err(|e| format!("{a} {v}: {e}"))
}

/// The default angular resolution of `roemer cce`. With 16 (before 0.13) the evolution under-resolved the R1 binary's
/// record (l ≤ 16): the even-l, m = 0 strain drifted (h60 by −0.17 over 250 M at r = 30) and an analytic worldtube with
/// a slowly deformed, non-round shape grew spurious news (test `deformed_worldtube_radiates_no_news`;
/// plan_memory.md, 0.13). On that record the strain converges at 24: h20's memory over [−50, +35] M about the news
/// peak differs by 0.2 % between l_max 24 and 28 (by 3 % between 20 and 24).
pub const DEFAULT_L_MAX: usize = 24;

/// The modes as an output file: series `strain`, `news`, `psi4`, each with columns u, l{l}m{m}_re, l{l}m{m}_im.
pub fn modes_output(m: &ScriModes) -> RunOutput {
    let mut out = RunOutput::new();
    let mut cols = vec!["u".to_string()];
    for (l, mm) in mode_list(m.l_max) {
        cols.push(format!("l{l}m{mm}_re"));
        cols.push(format!("l{l}m{mm}_im"));
    }
    let refs: Vec<&str> = cols.iter().map(String::as_str).collect();
    for (name, field) in [("strain", &m.strain), ("news", &m.news), ("psi4", &m.psi4)] {
        out.declare(name, &refs);
        for (t, v) in m.u.iter().zip(field) {
            let mut row = vec![*t];
            for c in v {
                row.push(c.re);
                row.push(c.im);
            }
            out.push(name, &row);
        }
    }
    out.set_attr("conventions", "spin-weight -2 modes; h = r (h+ - i hx) at null infinity, N = dh/du, Psi4 = -d2h/du2 in the linear regime (the SXS and SpECTRE CCE conventions); u = the asymptotically inertial retarded time");
    out
}

/// The modes of an output of `roemer cce` (series `strain`, `news`, `psi4`).
pub fn modes_from_output(o: &RunOutput) -> Result<ScriModes, String> {
    let strain = o.series("strain").ok_or("no series 'strain' (not an output of roemer cce)")?;
    let mut l_max = 2;
    while strain.columns.iter().any(|c| c == &format!("l{}m0_re", l_max + 1)) {
        l_max += 1;
    }
    let modes = mode_list(l_max);
    let mut out = ScriModes { l_max, u: strain.rows.iter().map(|r| r[0]).collect(), ..Default::default() };
    for (name, dest) in [("strain", &mut out.strain), ("news", &mut out.news), ("psi4", &mut out.psi4)] {
        let s = o.series(name).ok_or(format!("no series '{name}'"))?;
        let idx: Vec<(usize, usize)> = modes
            .iter()
            .map(|(l, m)| {
                let at = |c: String| s.columns.iter().position(|x| *x == c).ok_or(format!("series '{name}': no column {c}"));
                Ok((at(format!("l{l}m{m}_re"))?, at(format!("l{l}m{m}_im"))?))
            })
            .collect::<Result<_, String>>()?;
        *dest = s.rows.iter().map(|r| idx.iter().map(|&(a, b)| C64::new(r[a], r[b])).collect()).collect();
    }
    Ok(out)
}

/// Add the energy-flux memory J_E(u) per (l, m) ([`energy_flux_memory`], from the news up to the output's l) to `out`
/// as the series `memory` (columns as `strain`), and the balance-law report over [−50, +80] `mass` about the peak of
/// |N₂₂| as attributes `memory.*`; returns the report (None if the output does not cover the window).
pub fn add_memory(out: &mut RunOutput, m: &ScriModes, mass: f64) -> Option<BalanceReport> {
    let je = energy_flux_memory(&m.u, &m.news, m.l_max, m.l_max);
    let mut cols = vec!["u".to_string()];
    for (l, mm) in mode_list(m.l_max) {
        cols.push(format!("l{l}m{mm}_re"));
        cols.push(format!("l{l}m{mm}_im"));
    }
    let refs: Vec<&str> = cols.iter().map(String::as_str).collect();
    out.declare("memory", &refs);
    for (t, v) in m.u.iter().zip(&je) {
        let mut row = vec![*t];
        for c in v {
            row.push(c.re);
            row.push(c.im);
        }
        out.push("memory", &row);
    }
    out.set_attr(
        "memory.definition",
        "the energy-flux memory J_E,lm(u) = (1/sqrt((l-1) l (l+1) (l+2))) int du oint |N|^2 conj(Y_lm) dOmega from the first output time (Mitman et al. 2021, arXiv:2011.01309, eqs. 13-15a)",
    );
    let modes = mode_list(m.l_max);
    let (k20, k22) = (modes.iter().position(|&x| x == (2, 0))?, modes.iter().position(|&x| x == (2, 2))?);
    let re = |f: &[Vec<C64>], k: usize| -> Vec<f64> { f.iter().map(|v| v[k].re).collect() };
    let n22: Vec<C64> = m.news.iter().map(|v| v[k22]).collect();
    let r = balance_report(&m.u, &re(&m.strain, k20), &re(&m.news, k20), &re(&je, k20), &n22, mass)?;
    for (k, v) in [
        ("mass", mass),
        ("news_peak", r.peak),
        ("dh20", r.dh20),
        ("d_int_news20", r.d_int_news20),
        ("d_je20", r.d_je20),
        ("strain_against_news", r.strain_against_news()),
        ("balance_residual", r.balance_residual()),
    ] {
        out.set_attr(&format!("memory.{k}"), &format!("{v}"));
    }
    Some(r)
}

/// The mass of `--mass`, the unit of the memory report's windows: with one that is not positive there are none, or they are
/// the wrong way round.
fn positive_mass(m: f64) -> Result<f64, String> {
    if m > 0.0 && m.is_finite() { Ok(m) } else { Err(format!("--mass {m}: the total mass must be positive")) }
}

/// The value of `--filter`.
fn filter_form(v: &str) -> Result<StateFilter, String> {
    match v {
        "replace" => Ok(StateFilter::Replace),
        "remove" => Ok(StateFilter::Remove),
        _ => Err(format!("--filter {v}: replace or remove")),
    }
}

/// The report as `roemer cce` prints it.
fn print_report(r: Option<BalanceReport>, m: &ScriModes, mass: f64) {
    match r {
        Some(r) => println!(
            "  memory over [{}, +{}] M about the (2,2) news peak at u = {:.2} (M = {mass}): Δh20 = {:.5e}, Δ∫N20 du = {:.5e}, ΔJ_E,20 = {:.5e}; h against N {:+.2} %, balance-law residual (Δh20 − ΔJ_E,20)/ΔJ_E,20 {:+.2} %",
            EARLY.0,
            LATE.1,
            r.peak,
            r.dh20,
            r.d_int_news20,
            r.d_je20,
            100.0 * r.strain_against_news(),
            100.0 * r.balance_residual()
        ),
        None => println!(
            "  memory: J_E written; no balance-law report (the output, u = {:.1} … {:.1}, does not cover [{}, +{}] M = {mass} about the (2,2) news peak)",
            m.u.first().copied().unwrap_or(0.0),
            m.u.last().copied().unwrap_or(0.0),
            EARLY.0,
            LATE.1
        ),
    }
}

/// `roemer cce memory CCE.h5 [--mass M] [--out FILE.h5]`: the energy-flux memory and the balance-law report of an
/// existing output of `roemer cce`; with `--out`, the output with the series `memory` added is written there.
pub fn run_memory(args: &[String]) -> Result<(), Failed> {
    let (mut mass, mut out) = (1.0f64, None);
    let file = arguments(args, "output of roemer cce", |a, val| {
        match a {
            "--mass" => mass = positive_mass(number(a, val()?)?)?,
            "--out" => out = Some(PathBuf::from(val()?)),
            _ => return Ok(false),
        }
        Ok(true)
    })?;
    let file = file.ok_or(Failed::Arguments("give the output of roemer cce".into()))?;
    let mut o = RunOutput::read(Path::new(&file))?;
    let m = modes_from_output(&o).map_err(|e| format!("{file}: {e}"))?;
    println!("{file}: modes l ≤ {}, u = {:.1} … {:.1}", m.l_max, m.u.first().copied().unwrap_or(0.0), m.u.last().copied().unwrap_or(0.0));
    let r = add_memory(&mut o, &m, mass);
    print_report(r, &m, mass);
    if let Some(path) = out {
        o.write(&path)?;
        println!("  wrote {}", path.display());
    }
    Ok(())
}

/// The worldtube series to evolve. A series has its observer's `name`, or `cce_worldtube`; the observer records its radius as
/// `<series>.radius`, which tells a worldtube whatever it is called. With no `--series` a single one is taken; of several,
/// the one whose recorded radius is `--radius`; otherwise the error names them all with their radii.
pub fn pick_series(o: &RunOutput, requested: Option<&str>, radius: Option<f64>) -> Result<String, String> {
    let radius_of = |name: &str| o.attr(&format!("{name}.radius")).and_then(|v| v.parse::<f64>().ok());
    let found: Vec<String> = o
        .all_series()
        .map(|(name, _)| name)
        .filter(|n| *n == "cce_worldtube" || radius_of(n).is_some())
        .map(str::to_string)
        .collect();
    let listing = || {
        found
            .iter()
            .map(|n| match radius_of(n) {
                Some(r) => format!("{n} (r = {r})"),
                None => n.clone(),
            })
            .collect::<Vec<_>>()
            .join(", ")
    };
    if let Some(name) = requested {
        return match o.series(name) {
            Some(_) => Ok(name.to_string()),
            None if found.is_empty() => Err(format!("no series '{name}', and no worldtube series in the file (a run with a [[observe]] kind = \"cce_worldtube\" writes one)")),
            None => Err(format!("no series '{name}'; the worldtube series in the file: {}", listing())),
        };
    }
    match found.len() {
        0 => Err("no worldtube series in the file (a run with a [[observe]] kind = \"cce_worldtube\" writes one)".to_string()),
        1 => Ok(found[0].clone()),
        _ => {
            if let Some(r) = radius {
                let at: Vec<&String> = found.iter().filter(|n| radius_of(n).is_some_and(|x| same_radius(x, r))).collect();
                if at.len() == 1 {
                    return Ok(at[0].clone());
                }
            }
            Err(format!("{} worldtube series in the file: {}; choose one with --series NAME (or --radius R)", found.len(), listing()))
        }
    }
}

/// Whether the radius `given` is the `recorded` one.
fn same_radius(recorded: f64, given: f64) -> bool {
    (recorded - given).abs() <= 1e-9 * given.abs().max(1.0)
}

/// The radius of the worldtube `series`: the one its observer recorded. `--radius` is for a file without it; one that says otherwise is refused.
pub fn worldtube_radius(o: &RunOutput, series: &str, given: Option<f64>) -> Result<f64, String> {
    let recorded = o.attr(&format!("{series}.radius")).and_then(|v| v.parse::<f64>().ok());
    match (recorded, given) {
        (Some(r), Some(g)) if !same_radius(r, g) => Err(format!("--radius {g}: the series {series} was recorded at r = {r}, and its data belong to that radius only; leave --radius out")),
        (_, Some(g)) => Ok(g),
        (Some(r), None) => Ok(r),
        (None, None) => Err("the worldtube radius is not in the file: give --radius".into()),
    }
}

/// The default output: `RUN_cce.h5` for the series `cce_worldtube`, `RUN_cce_N.h5` for `cce_worldtube_N` (so that the
/// worldtubes of one run do not overwrite each other's result).
pub fn default_output(file: &str, series: &str) -> PathBuf {
    let stem = file.strip_suffix(".h5").unwrap_or(file);
    match series.strip_prefix("cce_worldtube") {
        Some(rest) => PathBuf::from(format!("{stem}_cce{rest}.h5")),
        None => PathBuf::from(format!("{stem}_{series}.h5")),
    }
}

/// The retarded time of the first hypersurface: the record's first sample by default; with `--t-start T`, the first
/// worldtube sample at or after T (the initial hypersurface is then set there exactly as it is at the record's start,
/// from a recorded sample rather than an interpolated one). Starting later lets the Cauchy run's junk radiation and
/// its gauge's first adjustment pass the worldtube before the characteristic evolution begins.
pub fn start_time(times: &[f64], requested: Option<f64>) -> Result<f64, String> {
    let first = *times.first().ok_or("the worldtube record is empty")?;
    match requested {
        None => Ok(first),
        Some(t) => times
            .iter()
            .copied()
            .find(|&s| s >= t - 1e-9 * t.abs().max(1.0))
            .ok_or(format!("--t-start {t} is after the record's last sample {}", times.last().unwrap())),
    }
}

/// Run `roemer cce` with its arguments (without the command).
pub fn run(args: &[String]) -> Result<(), Failed> {
    if args.first().map(String::as_str) == Some("memory") {
        return run_memory(&args[1..]);
    }
    let mut series: Option<String> = None;
    let (mut radius, mut t_start, mut t_end, mut out) = (None, None, None, None);
    let (mut l_max, mut n_radial, mut dt, mut l_out) = (DEFAULT_L_MAX, 12usize, 0.2f64, 8usize);
    let (mut n_phi, mut l_record, mut l_filter) = (None, None, None);
    let mut mass = 1.0f64;
    let mut state_filter = StateFilter::default();
    let file = arguments(args, "run's output", |a, val| {
        match a {
            "--series" => series = Some(val()?),
            "--radius" => radius = Some(number(a, val()?)?),
            "--l-max" => l_max = number(a, val()?)?,
            "--radial" => n_radial = number(a, val()?)?,
            "--dt" => dt = number(a, val()?)?,
            "--t-start" => t_start = Some(number(a, val()?)?),
            "--t-end" => t_end = Some(number(a, val()?)?),
            "--l-out" => l_out = number(a, val()?)?,
            "--n-phi" => n_phi = Some(number(a, val()?)?),
            "--l-record" => l_record = Some(number(a, val()?)?),
            "--l-filter" => l_filter = Some(number(a, val()?)?),
            "--filter" => state_filter = filter_form(&val()?)?,
            "--mass" => mass = positive_mass(number(a, val()?)?)?,
            "--out" => out = Some(PathBuf::from(val()?)),
            _ => return Ok(false),
        }
        Ok(true)
    })?;
    let file = file.ok_or(Failed::Arguments("give a run's output".into()))?;
    let o = RunOutput::read(Path::new(&file))?;
    let series = pick_series(&o, series.as_deref(), radius).map_err(|e| format!("{file}: {e}"))?;
    let s = o.series(&series).expect("picked from the file");
    let radius = worldtube_radius(&o, &series, radius).map_err(|e| format!("{file}: {e}"))?;
    let mut wt = ModalWorldtube::from_series(s, radius)?;
    let gap = wt.gap();
    if let Some(g) = &gap {
        eprintln!("{file}: warning: {g}");
    }

    let (t0, t1) = (wt.times[0], *wt.times.last().unwrap());
    let start = start_time(&wt.times, t_start)?;
    if start >= t_end.unwrap_or(t1) {
        return Err(format!("the evolution would start at {start}, not before its end {}", t_end.unwrap_or(t1)).into());
    }
    let mut params = CceParams::new(l_max, n_radial, dt, start, t_end.unwrap_or(t1));
    if let Some(n) = n_phi {
        if n < 2 * l_max + 1 {
            return Err(Failed::Arguments(format!("--n-phi {n}: at least 2 l_max + 1 = {}", 2 * l_max + 1)));
        }
        params.n_phi = n;
    }
    if let Some(l) = l_filter {
        params.l_filter = l;
    }
    params.state_filter = state_filter;
    // the recorded modes the filtered evolution can follow: by default l ≤ l_filter (modes above it in the boundary
    // data spoiled the memory at r = 30 in the CCE gate, plan_cce_gate.md section 13)
    wt.truncate(l_record.unwrap_or(params.l_filter));
    println!(
        "{file}: series {series}, worldtube r = {radius}, record l ≤ {}, {} samples, t = {t0} … {t1}; evolving u = {} … {} with l_max = {l_max}, {n_radial} radial points, du = {dt}",
        wt.l_max,
        wt.times.len(),
        params.t_start,
        params.t_end
    );
    // a tensor mode l has Cartesian components up to l + 2 (what the record holds), and moves the angular coordinates' Cartesian
    // components up to l + 1 (what the evolution filters): cut there, it makes news that is not radiation
    let sound = (wt.l_max.min(l_record.unwrap_or(params.l_filter)).saturating_sub(2)).min(params.l_filter.saturating_sub(1));
    if l_out.min(l_max) > sound {
        println!("  note: the modes l > {sound} of the output are not reliable: mode l needs a record to l + 2 and --l-max of at least l + 3");
    }
    let clock = std::time::Instant::now();
    let mut cce = Cce::new(params, &wt)?;
    let samples = cce.run()?;
    let modes = scri_modes(&cce.grid, &samples, dt, l_out.min(l_max), 8);
    let path = out.unwrap_or_else(|| default_output(&file, &series));
    let mut output = modes_output(&modes);
    output.set_attr("source", &file);
    if let Some(g) = &gap {
        output.set_attr("warning", g);
    }
    output.set_attr("worldtube_radius", &format!("{radius}"));
    let form = if state_filter == StateFilter::Remove { ", filter = remove" } else { "" };
    output.set_attr("cce", &format!("l_max = {l_max}, radial points = {n_radial}, du = {dt}{form}"));
    let energy = super::energy::energy_by_l(&modes);
    for (i, e) in energy.iter().enumerate() {
        output.set_attr(&format!("energy.l{}", i + 2), &format!("{e:.6e}"));
    }
    let report = add_memory(&mut output, &modes, mass);
    output.write(&path)?;
    let k22 = mode_list(modes.l_max).iter().position(|&(l, m)| (l, m) == (2, 2)).unwrap();
    let peak = modes.strain.iter().map(|v| v[k22].abs()).fold(0.0, f64::max);
    println!("  {} hypersurfaces in {:.1} s; max |h22| = {peak:.4e}; wrote {}", samples.len(), clock.elapsed().as_secs_f64(), path.display());
    println!("{}", super::energy::report(&energy));
    print_report(report, &modes, mass);
    Ok(())
}
