//! `roemer cce RUN.h5`: the characteristic evolution of a run's `cce_worldtube` record, writing h, N and Ψ₄ at null
//! infinity per (l, m). Post-processing on the processor: the characteristic evolution works on one sphere's worth of
//! data per hypersurface (a few hundred angular points times a dozen radial ones), seconds to minutes for a binary, so
//! it needs no GPU.

use super::evolve::{mode_list, scri_modes, Cce, CceParams, ScriModes};
use super::worldtube::ModalWorldtube;
use crate::run::output::RunOutput;
use std::path::{Path, PathBuf};

pub const USAGE: &str = "usage: roemer cce RUN.h5 [--series cce_worldtube] [--radius R] [--l-max 16] [--radial 12] [--dt 0.2] \
[--t-start T] [--t-end T] [--l-out 8] [--out FILE.h5]";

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

/// Run `roemer cce` with its arguments (without the command).
pub fn run(args: &[String]) -> Result<(), String> {
    let mut file = None;
    let mut series = "cce_worldtube".to_string();
    let (mut radius, mut t_start, mut t_end, mut out) = (None, None, None, None);
    let (mut l_max, mut n_radial, mut dt, mut l_out) = (16usize, 12usize, 0.2f64, 8usize);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{a} needs a value"));
        let num = |s: String| s.parse::<f64>().map_err(|e| format!("{a}: {e}"));
        match a.as_str() {
            "--series" => series = val()?,
            "--radius" => radius = Some(num(val()?)?),
            "--l-max" => l_max = num(val()?)? as usize,
            "--radial" => n_radial = num(val()?)? as usize,
            "--dt" => dt = num(val()?)?,
            "--t-start" => t_start = Some(num(val()?)?),
            "--t-end" => t_end = Some(num(val()?)?),
            "--l-out" => l_out = num(val()?)? as usize,
            "--out" => out = Some(PathBuf::from(val()?)),
            f if file.is_none() && !f.starts_with("--") => file = Some(f.to_string()),
            f => return Err(format!("unexpected argument {f}\n{USAGE}")),
        }
    }
    let file = file.ok_or(USAGE)?;
    let o = RunOutput::read(Path::new(&file))?;
    let s = o.series(&series).ok_or(format!("{file}: no series '{series}' (a run with a [[observe]] kind = \"cce_worldtube\" writes it)"))?;
    let radius = match radius {
        Some(r) => r,
        None => o.attr(&format!("{series}.radius")).and_then(|v| v.parse().ok()).ok_or("the worldtube radius is not in the file: give --radius")?,
    };
    let wt = ModalWorldtube::from_series(s, radius)?;
    let (t0, t1) = (wt.times[0], *wt.times.last().unwrap());
    let params = CceParams::new(l_max, n_radial, dt, t_start.unwrap_or(t0), t_end.unwrap_or(t1));
    println!(
        "{file}: worldtube r = {radius}, record l ≤ {}, {} samples, t = {t0} … {t1}; evolving u = {} … {} with l_max = {l_max}, {n_radial} radial points, du = {dt}",
        wt.l_max,
        wt.times.len(),
        params.t_start,
        params.t_end
    );
    let clock = std::time::Instant::now();
    let mut cce = Cce::new(params, &wt)?;
    let samples = cce.run()?;
    let modes = scri_modes(&cce.grid, &samples, dt, l_out.min(l_max), 8);
    let path = out.unwrap_or_else(|| PathBuf::from(file.trim_end_matches(".h5").to_string() + "_cce.h5"));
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
