//! `roemer cce RUN.h5`: the characteristic evolution of a run's `cce_worldtube` record, writing h, N and Ψ₄ at null
//! infinity per (l, m). Post-processing on the processor: the characteristic evolution works on one sphere's worth of
//! data per hypersurface (a few hundred angular points times a dozen radial ones), seconds to minutes for a binary, so
//! it needs no GPU.

use super::evolve::{mode_list, scri_modes, Cce, CceParams, ScriModes};
use super::worldtube::ModalWorldtube;
use crate::run::output::RunOutput;
use std::path::{Path, PathBuf};

pub const USAGE: &str = "usage: roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 16] [--radial 12] [--dt 0.2] \
[--t-start T] [--t-end T] [--l-out 8] [--out FILE.h5] [--l-filter L] [--l-record L] [--n-phi N]";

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

/// The worldtube series to evolve. A run names its observers' series `cce_worldtube`, or `cce_worldtube_N` when it
/// has several observers (N = the observer's place in the run file), so with no `--series` the file's worldtube
/// series are listed: a single one is taken; of several, the one whose recorded radius is `--radius`; otherwise the
/// error names them all with their radii.
pub fn pick_series(o: &RunOutput, requested: Option<&str>, radius: Option<f64>) -> Result<String, String> {
    let radius_of = |name: &str| o.attr(&format!("{name}.radius")).and_then(|v| v.parse::<f64>().ok());
    let found: Vec<String> = o
        .all_series()
        .map(|(name, _)| name)
        .filter(|n| *n == "cce_worldtube" || n.strip_prefix("cce_worldtube_").is_some_and(|k| !k.is_empty() && k.chars().all(|c| c.is_ascii_digit())))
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
                let at: Vec<&String> = found.iter().filter(|n| radius_of(n).is_some_and(|x| (x - r).abs() <= 1e-9 * r.abs().max(1.0))).collect();
                if at.len() == 1 {
                    return Ok(at[0].clone());
                }
            }
            Err(format!("{} worldtube series in the file: {}; choose one with --series NAME (or --radius R)", found.len(), listing()))
        }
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
pub fn run(args: &[String]) -> Result<(), String> {
    let mut file = None;
    let mut series: Option<String> = None;
    let (mut radius, mut t_start, mut t_end, mut out) = (None, None, None, None);
    let (mut l_max, mut n_radial, mut dt, mut l_out) = (16usize, 12usize, 0.2f64, 8usize);
    let (mut n_phi, mut l_record, mut l_filter) = (None, None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{a} needs a value"));
        let num = |s: String| s.parse::<f64>().map_err(|e| format!("{a}: {e}"));
        match a.as_str() {
            "--series" => series = Some(val()?),
            "--radius" => radius = Some(num(val()?)?),
            "--l-max" => l_max = num(val()?)? as usize,
            "--radial" => n_radial = num(val()?)? as usize,
            "--dt" => dt = num(val()?)?,
            "--t-start" => t_start = Some(num(val()?)?),
            "--t-end" => t_end = Some(num(val()?)?),
            "--l-out" => l_out = num(val()?)? as usize,
            "--n-phi" => n_phi = Some(num(val()?)? as usize),
            "--l-record" => l_record = Some(num(val()?)? as usize),
            "--l-filter" => l_filter = Some(num(val()?)? as usize),
            "--out" => out = Some(PathBuf::from(val()?)),
            f if file.is_none() && !f.starts_with("--") => file = Some(f.to_string()),
            f => return Err(format!("unexpected argument {f}\n{USAGE}")),
        }
    }
    let file = file.ok_or(USAGE)?;
    let o = RunOutput::read(Path::new(&file))?;
    let series = pick_series(&o, series.as_deref(), radius).map_err(|e| format!("{file}: {e}"))?;
    let s = o.series(&series).expect("picked from the file");
    let radius = match radius {
        Some(r) => r,
        None => o.attr(&format!("{series}.radius")).and_then(|v| v.parse().ok()).ok_or("the worldtube radius is not in the file: give --radius")?,
    };
    let mut wt = ModalWorldtube::from_series(s, radius)?;

    let (t0, t1) = (wt.times[0], *wt.times.last().unwrap());
    let start = start_time(&wt.times, t_start)?;
    if start >= t_end.unwrap_or(t1) {
        return Err(format!("the evolution would start at {start}, not before its end {}", t_end.unwrap_or(t1)));
    }
    let mut params = CceParams::new(l_max, n_radial, dt, start, t_end.unwrap_or(t1));
    if let Some(n) = n_phi {
        if n < 2 * l_max + 1 {
            return Err(format!("--n-phi {n}: at least 2 l_max + 1 = {}", 2 * l_max + 1));
        }
        params.n_phi = n;
    }
    if let Some(l) = l_filter {
        params.l_filter = l;
    }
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
    let clock = std::time::Instant::now();
    let mut cce = Cce::new(params, &wt)?;
    let samples = cce.run()?;
    let modes = scri_modes(&cce.grid, &samples, dt, l_out.min(l_max), 8);
    let path = out.unwrap_or_else(|| default_output(&file, &series));
    let mut output = modes_output(&modes);
    output.set_attr("source", &file);
    output.set_attr("worldtube_radius", &format!("{radius}"));
    output.set_attr("cce", &format!("l_max = {l_max}, radial points = {n_radial}, du = {dt}"));
    output.write(&path)?;
    let k22 = mode_list(modes.l_max).iter().position(|&(l, m)| (l, m) == (2, 2)).unwrap();
    let peak = modes.strain.iter().map(|v| v[k22].abs()).fold(0.0, f64::max);
    println!("  {} hypersurfaces in {:.1} s; max |h22| = {peak:.4e}; wrote {}", samples.len(), clock.elapsed().as_secs_f64(), path.display());
    Ok(())
}
