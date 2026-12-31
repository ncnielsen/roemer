//! The release integration test (roadmap 6r, user decision 13 Dec 2026): a few real simulations end to end — run
//! file, initial data, evolution on the GPU, refinement boxes moving and merging, horizon finder, wave extraction,
//! analysis — and their results compared with the reference values in `benchmarks/regression/reference.toml`.
//! It catches regressions that the unit tests cannot see. About 5 hours on an RTX 4090 (eight cases), so it is `#[ignore]`d:
//!
//! ```sh
//! cargo test --release -p roemer --test release_regression -- --ignored --nocapture
//! NR_REGRESSION_CASES=star,headon cargo test ...      # a subset (case names as in the reference file)
//! NR_REGRESSION_RECORD=1 cargo test ...               # write the measured values as the new references
//! NR_REGRESSION_OUTPUTS=dir1:dir2 cargo test ...      # measure existing outputs (<run file stem>.h5) instead of running
//!                                                     (relative folders from the repository's root)
//! NR_REGRESSION_OUT=DIR cargo test ...                # where the runs write (default target/release-regression/<time>)
//! ```
//!
//! `benchmarks/regression/run.sh` runs it on the GPU machine and keeps the log. The quantities are computed from
//! the HDF5 output with the code paths of the tools (`roemer_core::analysis::waveforms::analyse` is `roemer waves`,
//! `roemer_core::cce::cli::run` is `roemer cce`). The test that is not ignored, `plumbing_on_a_tiny_cpu_run`,
//! proves the running, measuring, comparing and recording on a run of a few steps on the processor; the other tests
//! that are not ignored check the measures one by one.
//!
//! Every passed comparison with a paper keeps its essence here or in a short known-answer test (decision D45): some
//! quantities compare with the paper's number within the pass mark agreed before the comparison (the reference is the
//! paper's value, the tolerance the mark), others pin the judged run's own numbers.
#![cfg(feature = "cli")]
use roemer_core::run::output::RunOutput;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// One quantity of the reference file.
#[derive(Clone, Debug)]
struct Quantity {
    name: String,
    /// How it is measured: mean_after, first_finite, last_finite, value_at, end_time, peak_time,
    /// waves_extrapolated_energy, waves_extrapolated_jz.
    measure: String,
    table: toml::Table,
    /// None: "to be recorded".
    reference: Option<f64>,
    /// A value proposed from an older output while the reference is still to be recorded (shown, not compared).
    proposed: Option<f64>,
    tolerance: f64,
    relative: bool,
}

#[derive(Clone, Debug)]
struct Case {
    name: String,
    run_file: String,
    /// "completed" (the default) or "non-finite": the run is expected to stop with a non-finite state (a star
    /// collapse ends a few units after the horizon forms, roadmap 2n).
    end: String,
    gpu: bool,
    quantities: Vec<Quantity>,
}

fn parse_reference(text: &str) -> Result<Vec<Case>, String> {
    let root: toml::Table = text.parse().map_err(|e| format!("reference file: {e}"))?;
    let cases = root.get("case").and_then(|c| c.as_array()).ok_or("reference file: no [[case]]")?;
    let mut out = Vec::new();
    for c in cases {
        let c = c.as_table().ok_or("[[case]] is not a table")?;
        let s = |t: &toml::Table, k: &str| t.get(k).and_then(|v| v.as_str()).map(String::from);
        let name = s(c, "name").ok_or("[[case]] without name")?;
        let run_file = s(c, "run_file").ok_or(format!("case {name}: no run_file"))?;
        let end = s(c, "end").unwrap_or_else(|| "completed".into());
        if end != "completed" && end != "non-finite" {
            return Err(format!("case {name}: end = \"{end}\" (completed or non-finite)"));
        }
        let gpu = c.get("gpu").and_then(|v| v.as_bool()).unwrap_or(false);
        let mut quantities = Vec::new();
        for q in c.get("quantity").and_then(|q| q.as_array()).ok_or(format!("case {name}: no [[case.quantity]]"))? {
            let q = q.as_table().ok_or("[[case.quantity]] is not a table")?;
            let qn = s(q, "name").ok_or(format!("case {name}: a quantity without name"))?;
            let num = |k: &str| q.get(k).and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64)));
            let reference = match q.get("reference") {
                Some(toml::Value::String(r)) if r == "to be recorded" => None,
                Some(_) => Some(num("reference").ok_or(format!("{name}.{qn}: reference is neither a number nor \"to be recorded\""))?),
                None => return Err(format!("{name}.{qn}: no reference")),
            };
            let relative = match s(q, "tolerance_kind").as_deref() {
                Some("relative") | None => true,
                Some("absolute") => false,
                Some(k) => return Err(format!("{name}.{qn}: tolerance_kind = \"{k}\" (relative or absolute)")),
            };
            quantities.push(Quantity {
                name: qn.clone(),
                measure: s(q, "measure").ok_or(format!("{name}.{qn}: no measure"))?,
                table: q.clone(),
                reference,
                proposed: num("proposed"),
                tolerance: num("tolerance").ok_or(format!("{name}.{qn}: no tolerance"))?,
                relative,
            });
        }
        out.push(Case { name, run_file, end, gpu, quantities });
    }
    Ok(out)
}

/// A run file of one of the kinds `roemer run` reads (the common reader's, the generalized harmonic formulation, or
/// scalar–Gauss–Bonnet gravity), parsed.
enum RunKind {
    Main(Box<roemer_core::run::runfile::RunFile>),
    Gh(String),
    Sgb(String),
}

impl RunKind {
    fn of(text: &str) -> Result<RunKind, String> {
        if roemer_core::spacetime::gh::runfile::is_gh(text) {
            Ok(RunKind::Gh(roemer_core::spacetime::gh::runfile::parse(text)?.device))
        } else if roemer_core::spacetime::sgb::runfile::is_sgb(text) {
            Ok(RunKind::Sgb(roemer_core::spacetime::sgb::runfile::parse(text)?.device))
        } else {
            Ok(RunKind::Main(Box::new(roemer_core::run::runfile::parse(text).map_err(|e| e.to_string())?)))
        }
    }

    fn device(&self) -> &str {
        match self {
            RunKind::Main(rf) => rf.device.kind.name(),
            RunKind::Gh(d) | RunKind::Sgb(d) => d,
        }
    }
}

/// The rows of `series` with column `column` as (t, value).
fn column(o: &RunOutput, series: &str, column: &str) -> Result<Vec<(f64, f64)>, String> {
    let s = o.series(series).ok_or(format!("no series '{series}'"))?;
    let k = s.columns.iter().position(|c| c == column).ok_or(format!("series '{series}' has no column '{column}' (columns: {})", s.columns.join(", ")))?;
    Ok(s.rows.iter().map(|r| (r[0], r[k])).collect())
}

/// The measures this test knows (see the reference file's header).
const MEASURES: [&str; 21] = [
    "mean_after",
    "first_finite",
    "last_finite",
    "max_value",
    "value_at",
    "end_time",
    "peak_time",
    "peak_value",
    "waves_extrapolated_energy",
    "waves_extrapolated_jz",
    "attribute",
    "spectrum_peak",
    "spectrum_peak_k",
    "news_mismatch",
    "memory_growth_ratio",
    "ringdown_frequency",
    "ringdown_damping",
    "head_on_energy",
    "hole_throat",
    "hole_lapse",
    "hole_curvature",
];

/// What a measure may need besides the run's output: the output file (for `roemer cce`), a folder for derived
/// outputs, the repository (for stored reference data), and the outputs of `roemer cce` already made, by
/// worldtube series and arguments.
struct Cx<'a> {
    h5: Option<&'a Path>,
    work: &'a Path,
    base: &'a Path,
    cce: BTreeMap<String, Result<RunOutput, String>>,
}

impl<'a> Cx<'a> {
    fn new(h5: Option<&'a Path>, work: &'a Path, base: &'a Path) -> Self {
        Cx { h5, work, base, cce: BTreeMap::new() }
    }
}

/// The output a quantity is measured on: the run's, or with `cce = "SERIES"` that of `roemer cce RUN.h5 --series
/// SERIES [cce_args …]`, made once per series and arguments into the work folder.
fn source<'o>(o: &'o RunOutput, q: &Quantity, cx: &'o mut Cx) -> Result<&'o RunOutput, String> {
    let Some(series) = q.table.get("cce").and_then(|v| v.as_str()) else { return Ok(o) };
    let extra: Vec<String> = match q.table.get("cce_args") {
        Some(a) => a.as_array().ok_or(format!("{}: cce_args is not an array", q.name))?.iter().map(|v| v.as_str().map(String::from).ok_or(format!("{}: cce_args holds a non-string", q.name))).collect::<Result<_, _>>()?,
        None => Vec::new(),
    };
    let key = format!("{series} {}", extra.join(" "));
    if !cx.cce.contains_key(&key) {
        let made: Result<RunOutput, String> = (|| {
            let h5 = cx.h5.ok_or_else(|| "no output file to run roemer cce on".to_string())?;
            std::fs::create_dir_all(cx.work).map_err(|e| format!("{}: {e}", cx.work.display()))?;
            let out = cx.work.join(format!("cce_{series}_{}.h5", cx.cce.len()));
            let mut args = vec![h5.display().to_string(), "--series".into(), series.to_string(), "--out".into(), out.display().to_string()];
            args.extend(extra.iter().cloned());
            roemer_core::cce::cli::run(&args).map_err(|e| format!("roemer cce {}: {e}", args.join(" ")))?;
            RunOutput::read(&out).map_err(|e| e.to_string())
        })();
        cx.cce.insert(key.clone(), made);
    }
    cx.cce[&key].as_ref().map_err(|e| format!("{}: {e}", q.name))
}

/// The rows of `series` with column `column` as (t, value); with `t_max`, only those at t ≤ t_max.
fn column_upto(o: &RunOutput, series: &str, column: &str, t_max: Option<f64>) -> Result<Vec<(f64, f64)>, String> {
    let mut c = self::column(o, series, column)?;
    if let Some(t) = t_max {
        c.retain(|p| p.0 <= t + 1e-9);
    }
    Ok(c)
}

/// The time of the largest |x| and its value: the vertex of the parabola fitted by least squares to the samples
/// within `half` of the largest sample (as the comparison tools do, `benchmarks/tools/cce_gate.py`).
fn fitted_peak(t: &[f64], a: &[f64], half: f64) -> Option<(f64, f64)> {
    let k = (0..a.len()).filter(|&k| a[k].is_finite()).max_by(|&x, &y| a[x].total_cmp(&a[y]))?;
    let mut m = [[0.0; 3]; 3];
    let mut r = [0.0; 3];
    for j in 0..t.len() {
        let x = t[j] - t[k];
        if x.abs() <= half && a[j].is_finite() {
            let p = [1.0, x, x * x];
            for u in 0..3 {
                r[u] += p[u] * a[j];
                for v in 0..3 {
                    m[u][v] += p[u] * p[v];
                }
            }
        }
    }
    let c = solve3(m, r)?;
    if c[2] >= 0.0 {
        return None;
    }
    let dx = -c[1] / (2.0 * c[2]);
    Some((t[k] + dx, c[0] + c[1] * dx + c[2] * dx * dx))
}

fn solve3(m: [[f64; 3]; 3], r: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: [[f64; 3]; 3]| m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let d = det(m);
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let mut x = [0.0; 3];
    for (i, xi) in x.iter_mut().enumerate() {
        let mut mi = m;
        for (row, ri) in mi.iter_mut().zip(r) {
            row[i] = ri;
        }
        *xi = det(mi) / d;
    }
    Some(x)
}

/// x(tq) by cubic Lagrange interpolation through the four samples around tq (None outside the samples).
fn interp(t: &[f64], x: &[(f64, f64)], tq: f64) -> Option<(f64, f64)> {
    let n = t.len();
    if n < 4 || tq < t[0] - 1e-9 || tq > t[n - 1] + 1e-9 {
        return None;
    }
    let i = t.partition_point(|&s| s <= tq).clamp(2, n - 2) - 2;
    let mut v = (0.0, 0.0);
    for j in i..i + 4 {
        let w: f64 = (i..i + 4).filter(|&k| k != j).map(|k| (tq - t[k]) / (t[j] - t[k])).product();
        v.0 += w * x[j].0;
        v.1 += w * x[j].1;
    }
    Some(v)
}

/// The mismatch 1 − |⟨a, b⟩| / (‖a‖ ‖b‖) of a(g) and b(g + s), minimised over the time shift s in [−5, 5] in steps of
/// 0.025 and over a constant phase (in the overlap's modulus), as `benchmarks/tools/cce_gate.py` computes it. Both
/// signals are given about their own peak; b must cover the window widened by the shifts.
fn mismatch(g: &[f64], ta: &[f64], a: &[(f64, f64)], tb: &[f64], b: &[(f64, f64)]) -> Result<f64, String> {
    let av: Vec<(f64, f64)> = g.iter().map(|&x| interp(ta, a, x).ok_or(format!("the signal does not cover t = {x} about its peak"))).collect::<Result<_, _>>()?;
    let na: f64 = av.iter().map(|v| v.0 * v.0 + v.1 * v.1).sum::<f64>().sqrt();
    let mut best = f64::INFINITY;
    for i in 0..=400 {
        let s = -5.0 + 0.025 * i as f64;
        let (mut re, mut im, mut nb) = (0.0, 0.0, 0.0);
        for (x, va) in g.iter().zip(&av) {
            let vb = interp(tb, b, x + s).ok_or(format!("the reference does not cover t = {} about its peak", x + s))?;
            re += va.0 * vb.0 + va.1 * vb.1;
            im += va.1 * vb.0 - va.0 * vb.1;
            nb += vb.0 * vb.0 + vb.1 * vb.1;
        }
        best = best.min(1.0 - re.hypot(im) / (na * nb.sqrt()));
    }
    Ok(best)
}

/// A sampled complex signal: the times and the (real, imaginary) values.
type Signal = (Vec<f64>, Vec<(f64, f64)>);

/// A complex mode `l{l}m{m}` of a `roemer cce` output's series as (u / mass, values).
fn cce_mode(o: &RunOutput, series: &str, mode: &str, mass: f64) -> Result<Signal, String> {
    let re = column(o, series, &format!("{mode}_re"))?;
    let im = column(o, series, &format!("{mode}_im"))?;
    Ok((re.iter().map(|p| p.0 / mass).collect(), re.iter().zip(&im).map(|(r, i)| (r.1, i.1)).collect()))
}

/// A stored reference waveform (CSV with a header row after `#` comments, first column u in units of its mass): the
/// columns `{name}_re`, `{name}_im` as (u, values).
fn reference_mode(path: &Path, name: &str) -> Result<Signal, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header: Vec<&str> = lines.next().ok_or(format!("{}: empty", path.display()))?.split(',').collect();
    let col = |c: &str| header.iter().position(|h| *h == c).ok_or(format!("{}: no column {c}", path.display()));
    let (kr, ki) = (col(&format!("{name}_re"))?, col(&format!("{name}_im"))?);
    let (mut u, mut x) = (Vec::new(), Vec::new());
    for l in lines {
        let v: Vec<f64> = l.split(',').map(|s| s.trim().parse::<f64>().map_err(|e| format!("{}: {e}", path.display()))).collect::<Result<_, _>>()?;
        u.push(v[0]);
        x.push((v[kr], v[ki]));
    }
    Ok((u, x))
}

/// The growth of the real part of x between two windows about `peak`: the mean of the samples in `late` minus that in
/// `early` (as `benchmarks/tools/cce_gate.py`, test G4).
fn growth(t: &[f64], x: &[(f64, f64)], peak: f64, early: [f64; 2], late: [f64; 2]) -> Result<f64, String> {
    let mean = |w: [f64; 2]| -> Result<f64, String> {
        let v: Vec<f64> = t.iter().zip(x).filter(|(s, _)| **s - peak >= w[0] - 1e-9 && **s - peak <= w[1] + 1e-9).map(|p| p.1 .0).collect();
        if v.is_empty() {
            return Err(format!("no sample in [{}, {}] about the peak", w[0], w[1]));
        }
        Ok(v.iter().sum::<f64>() / v.len() as f64)
    };
    Ok(mean(late)? - mean(early)?)
}

#[path = "../../gpu/examples/shared/hole_shape.rs"]
mod hole_shape;
use hole_shape::{least_squares, PlanePoint, Shape};

/// Frequency and damping of one damped wave fitted to a mode from 20 to 50 after its largest value at t ≥ `radius`, as check 1 of
/// `verification/new-checks-0.16/judge.py` fits it: a coarse search over both, then smaller and smaller steps.
fn ringing(mode: &[(f64, f64)], radius: f64) -> Result<(f64, f64), String> {
    let peak = mode.iter().filter(|p| p.0 >= radius && p.1.is_finite()).max_by(|a, b| a.1.abs().total_cmp(&b.1.abs())).ok_or("no value after the radius")?.0;
    if mode.last().unwrap().0 < peak + 49.5 {
        return Err(format!("the record ends less than 50 after the peak at {peak}"));
    }
    let (t, y): (Vec<f64>, Vec<f64>) = mode.iter().filter(|p| p.0 >= peak + 20.0 - 1e-9 && p.0 <= peak + 50.0 + 1e-9).copied().unzip();
    let residual = |w: f64, g: f64| {
        let wave = |f: fn(f64) -> f64| -> Vec<f64> { t.iter().map(|x| (-g * (x - t[0])).exp() * f(w * x)).collect() };
        let columns = [wave(f64::cos), wave(f64::sin)];
        least_squares(&columns, &y).map_or(f64::INFINITY, |c| (0..t.len()).map(|i| (y[i] - c[0] * columns[0][i] - c[1] * columns[1][i]).powi(2)).sum())
    };
    let best = |tried: &mut dyn Iterator<Item = (f64, f64)>| tried.map(|(w, g)| (residual(w, g), w, g)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
    let (_, mut w, mut g) = best(&mut (0..41).flat_map(|i| (0..37).map(move |j| (0.2 + 0.01 * i as f64, 0.02 + 0.005 * j as f64))));
    let (mut dw, mut dg) = (0.01, 0.005);
    for _ in 0..60 {
        // the middle first: of equal residuals the first is kept
        let (_, a, b) = best(&mut [0.0, -1.0, 1.0].into_iter().flat_map(|i| [0.0, -1.0, 1.0].map(|j| (w + i * dw, g + j * dg))));
        if (a, b) == (w, g) {
            (dw, dg) = (0.5 * dw, 0.5 * dg);
        }
        (w, g) = (a, b);
    }
    Ok((w, g))
}

/// The natural cubic spline through (t, y), at the places `at` (ascending t).
fn spline(t: &[f64], y: &[f64], at: &[f64]) -> Vec<f64> {
    let n = t.len();
    // second derivatives: a tridiagonal system
    let (mut c, mut d) = (vec![0.0; n], vec![0.0; n]);
    for i in 1..n - 1 {
        let (a, b) = (t[i] - t[i - 1], t[i + 1] - t[i]);
        let right = 6.0 * ((y[i + 1] - y[i]) / b - (y[i] - y[i - 1]) / a);
        let pivot = 2.0 * (a + b) - a * c[i - 1];
        c[i] = b / pivot;
        d[i] = (right - a * d[i - 1]) / pivot;
    }
    for i in (1..n - 1).rev() {
        d[i] -= c[i] * d[i + 1];
    }
    at.iter()
        .map(|x| {
            let i = t.partition_point(|s| s <= x).clamp(1, n - 1);
            let (h, a, b) = (t[i] - t[i - 1], t[i] - x, x - t[i - 1]);
            (d[i - 1] * a.powi(3) + d[i] * b.powi(3)) / (6.0 * h) + (y[i - 1] / h - d[i - 1] * h / 6.0) * a + (y[i] / h - d[i] * h / 6.0) * b
        })
        .collect()
}

/// The energy radiated by two holes that fall together along an axis (total mass 1), in l = 2, 3 and 4 (m = 0), at infinity, as
/// `verification/soft-checks/head-on-third/tools/judge.py` measures it: at every retarded time u, from 20 to 50 after the peak, a straight line in 1/R
/// through the spheres; both ends faded over 10; one integral over time by fixed-frequency integration (0.1).
fn head_on_energy(o: &RunOutput, series: &str, radii: &[f64]) -> Result<f64, String> {
    let areal: Vec<f64> = radii.iter().map(|r| r * (1.0 + 0.5 / r).powi(2)).collect();
    let tortoise: Vec<f64> = areal.iter().map(|r| r + 2.0 * (0.5 * r - 1.0).ln()).collect();
    let outer = column(o, series, &format!("r{}_l2m0_re", radii.last().ok_or("no radii")?))?;
    let delay = tortoise[radii.len() - 1];
    let peak = outer.iter().filter(|p| p.0 - delay > 30.0).max_by(|a, b| a.1.abs().total_cmp(&b.1.abs())).ok_or("the record is too short")?.0 - delay;
    let end = peak + 50.0;
    if end > outer.last().unwrap().0 - delay {
        return Err("the record ends before 50 after the peak".into());
    }
    let step = 0.1;
    let u: Vec<f64> = (0..).map(|i| 20.0 + step * i as f64).take_while(|u| *u < end).collect();
    let fade = |x: f64| 0.5 * (1.0 - (std::f64::consts::PI * (x / 10.0).clamp(0.0, 1.0)).cos());
    let mut energy = 0.0;
    for l in 2..=4 {
        let spheres: Vec<Vec<f64>> = (0..radii.len())
            .map(|i| {
                let (t, y): (Vec<f64>, Vec<f64>) = column(o, series, &format!("r{}_l{l}m0_re", radii[i]))?.into_iter().map(|p| (p.0 - tortoise[i], areal[i] * p.1)).unzip();
                Ok(spline(&t, &y, &u))
            })
            .collect::<Result<_, String>>()?;
        let columns = [vec![1.0; radii.len()], areal.iter().map(|r| 1.0 / r).collect()];
        let mut far: Vec<[f64; 2]> = Vec::with_capacity(4 * u.len());
        for (k, x) in u.iter().enumerate() {
            let y: Vec<f64> = spheres.iter().map(|s| s[k]).collect();
            far.push([least_squares(&columns, &y).ok_or("no line through the spheres")?[0] * fade(x - u[0]) * fade(u[u.len() - 1] - x), 0.0]);
        }
        far.resize(4 * u.len(), [0.0; 2]);
        let news = roemer_core::analysis::psi4::ffi_integrals(&far, step, 0.1).0;
        energy += news[..u.len()].iter().map(|n| n[0] * n[0]).sum::<f64>() * step / (16.0 * std::f64::consts::PI);
    }
    Ok(energy)
}

/// The shape of the hole at the last output of the observer `fields` of the run `h5`, the hole where the observer `track` has it.
fn settled_hole(o: &RunOutput, h5: &Path) -> Result<Shape, String> {
    let fields = o.series("fields").filter(|s| !s.rows.is_empty()).ok_or("no series 'fields'")?;
    let (last, t) = (fields.rows.len() - 1, fields.rows[fields.rows.len() - 1][0]);
    let hole = o.series("track").and_then(|s| s.rows.iter().find(|r| (r[0] - t).abs() < 1e-6)).ok_or(format!("no position of the hole at t = {t}"))?;
    Shape::of(o, h5, last, [hole[1], hole[2], hole[3]])
}

/// Measure one quantity on a run's output.
fn measure(o: &RunOutput, q: &Quantity, cx: &mut Cx) -> Result<f64, String> {
    let base = cx.base.to_path_buf();
    let h5 = cx.h5;
    let o = source(o, q, cx)?;
    let s = |k: &str| q.table.get(k).and_then(|v| v.as_str()).ok_or(format!("{}: needs {k}", q.name));
    let f = |k: &str| q.table.get(k).and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64))).ok_or(format!("{}: needs {k}", q.name));
    let pair = |k: &str, d: [f64; 2]| -> Result<[f64; 2], String> {
        match q.table.get(k) {
            None => Ok(d),
            Some(v) => {
                let a: Vec<f64> = v.as_array().map(|a| a.iter().filter_map(|x| x.as_float().or_else(|| x.as_integer().map(|i| i as f64))).collect()).unwrap_or_default();
                if a.len() == 2 { Ok([a[0], a[1]]) } else { Err(format!("{}: {k} must be two numbers", q.name)) }
            }
        }
    };
    // `t_max`: only the samples at t ≤ t_max count (a run that goes on longer than the quantity's definition)
    let t_max = f("t_max").ok();
    let col = |series: &str, c: &str| column_upto(o, series, c, t_max);
    match q.measure.as_str() {
        // the mean of the finite values at t ≥ t_min
        "mean_after" => {
            let t_min = f("t_min")?;
            let v: Vec<f64> = col(s("series")?, s("column")?)?.into_iter().filter(|(t, v)| *t >= t_min - 1e-9 && v.is_finite()).map(|p| p.1).collect();
            if v.is_empty() {
                return Err(format!("{}: no finite value at t ≥ {t_min}", q.name));
            }
            Ok(v.iter().sum::<f64>() / v.len() as f64)
        }
        // the first time the column is finite (e.g. a horizon found)
        "first_finite" => col(s("series")?, s("column")?)?.into_iter().find(|p| p.1.is_finite()).map(|p| p.0).ok_or(format!("{}: never finite", q.name)),
        // the last finite value
        "last_finite" => col(s("series")?, s("column")?)?.into_iter().rev().find(|p| p.1.is_finite()).map(|p| p.1).ok_or(format!("{}: never finite", q.name)),
        // the largest finite value
        "max_value" => col(s("series")?, s("column")?)?.into_iter().map(|p| p.1).filter(|v| v.is_finite()).max_by(f64::total_cmp).ok_or(format!("{}: never finite", q.name)),
        // the value at the sample nearest t (within half a sample interval)
        "value_at" => {
            let t = f("t")?;
            let c = col(s("series")?, s("column")?)?;
            let half = if c.len() > 1 { 0.5 * (c[1].0 - c[0].0).abs() } else { 0.0 };
            let p = c.iter().min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs())).ok_or(format!("{}: empty series", q.name))?;
            if (p.0 - t).abs() > half + 1e-9 {
                return Err(format!("{}: no sample at t = {t} (nearest {})", q.name, p.0));
            }
            Ok(p.1)
        }
        // the last sample time of the series (where the run ended)
        "end_time" => {
            let series = s("series")?;
            let first = o.series(series).ok_or(format!("no series '{series}'"))?.columns.first().cloned().unwrap_or_default();
            col(series, &first)?.last().map(|p| p.0).ok_or(format!("{}: empty series", q.name))
        }
        // the time of the maximum of |column + i column_im| on the samples as written, or its value: the vertex of the
        // parabola through the largest sample and its two neighbours
        "peak_time" | "peak_value" => {
            let re = col(s("series")?, s("column")?)?;
            let im = col(s("series")?, s("column_im")?)?;
            let a: Vec<(f64, f64)> = re.iter().zip(&im).map(|(r, i)| (r.0, r.1.hypot(i.1))).collect();
            let k = (0..a.len()).filter(|&k| a[k].1.is_finite()).max_by(|&x, &y| a[x].1.total_cmp(&a[y].1)).ok_or(format!("{}: no finite sample", q.name))?;
            if k == 0 || k + 1 == a.len() {
                return Err(format!("{}: the maximum is at the end of the series (t = {})", q.name, a[k].0));
            }
            let t = parabola_vertex(a[k - 1], a[k], a[k + 1]);
            if q.measure == "peak_time" {
                return Ok(t);
            }
            // the parabola's value at its vertex
            let ((x1, y1), (x2, y2), (x3, y3)) = (a[k - 1], a[k], a[k + 1]);
            let l = |x: f64, xa: f64, xb: f64, xc: f64| (x - xb) * (x - xc) / ((xa - xb) * (xa - xc));
            Ok(y1 * l(t, x1, x2, x3) + y2 * l(t, x2, x1, x3) + y3 * l(t, x3, x1, x2))
        }
        // `roemer waves FILE --mass M --order K [--series S]`: E_rad or J_z,rad extrapolated to infinity
        "waves_extrapolated_energy" | "waves_extrapolated_jz" => {
            let series = q.table.get("series").and_then(|v| v.as_str()).unwrap_or("waves");
            let order = q.table.get("order").and_then(|v| v.as_integer()).unwrap_or(2) as usize;
            let mut sr = o.series(series).ok_or(format!("{}: no series '{series}'", q.name))?.clone();
            if let Some(t) = t_max {
                sr.rows.retain(|r| r[0] <= t + 1e-9);
            }
            let a = roemer_core::analysis::waveforms::analyse(&sr, roemer_core::analysis::psi4::Psi4Vectors::of(o)?, f("mass")?, order, None)?;
            let x = a.extrapolated.ok_or(format!("{}: no extrapolation of order {order} from {} radii; {}", q.name, a.radii.len(), a.notes.join("; ")))?;
            Ok(if q.measure == "waves_extrapolated_energy" { x.e_rad } else { x.j_z })
        }
        // a number stored as an attribute of the output (e.g. `memory.dh20` of `roemer cce`)
        "attribute" => {
            let k = s("key")?;
            o.attr(k).ok_or(format!("{}: no attribute '{k}'", q.name))?.trim().parse::<f64>().map_err(|e| format!("{}: attribute '{k}': {e}", q.name))
        }
        // a spectrum Ω(k) written per shell (`gw_spectrum`: columns omega_1 … with the shells' k in `<series>_k`): the
        // largest value of the last row over the shells with k < k_max, divided by `scale`, or (spectrum_peak_k) that
        // shell's k divided by `k_unit`
        "spectrum_peak" | "spectrum_peak_k" => {
            let series = q.table.get("series").and_then(|v| v.as_str()).unwrap_or("gw_spectrum");
            let sp = o.series(series).ok_or(format!("{}: no series '{series}'", q.name))?;
            let ks = o.series(&format!("{series}_k")).and_then(|k| k.rows.first()).ok_or(format!("{}: no series '{series}_k'", q.name))?;
            let row = sp.rows.iter().rev().find(|r| t_max.is_none_or(|t| r[0] <= t + 1e-9)).ok_or(format!("{}: empty series", q.name))?;
            let first = sp.columns.iter().position(|c| c == "omega_1").ok_or(format!("{}: no column omega_1", q.name))?;
            let k_max = f("k_max")?;
            let (b, w) = ks.iter().zip(&row[first..]).enumerate().filter(|(_, (k, w))| **k < k_max - 1e-9 && w.is_finite()).max_by(|a, b| a.1 .1.total_cmp(b.1 .1)).map(|(b, (_, w))| (b, *w)).ok_or(format!("{}: no shell below k_max", q.name))?;
            Ok(if q.measure == "spectrum_peak" { w / f("scale")? } else { ks[b] / f("k_unit")? })
        }
        // on a `roemer cce` output: the mismatch of the (2,2) news with a stored reference, both about their own peak
        // (fitted within ±4), over `window` (default [−50, 80]) in steps of 0.1, time shift and phase optimised; times
        // in units of `mass`
        "news_mismatch" => {
            let mass = f("mass")?;
            let (u, n) = cce_mode(o, "news", "l2m2", mass)?;
            let (ur, nr) = reference_mode(&base.join(s("reference_data")?), "N_l2m2")?;
            let amp = |x: &[(f64, f64)]| -> Vec<f64> { x.iter().map(|v| v.0.hypot(v.1)).collect() };
            let (p, _) = fitted_peak(&u, &amp(&n), 4.0).ok_or(format!("{}: no peak of the news", q.name))?;
            let (pr, _) = fitted_peak(&ur, &amp(&nr), 4.0).ok_or(format!("{}: no peak of the reference's news", q.name))?;
            let w = pair("window", [-50.0, 80.0])?;
            let g: Vec<f64> = (0..).map(|i| w[0] + 0.1 * i as f64).take_while(|x| *x <= w[1] + 1e-9).collect();
            let shift = |t: &[f64], p: f64| -> Vec<f64> { t.iter().map(|x| x - p).collect() };
            mismatch(&g, &shift(&u, p), &n, &shift(&ur, pr), &nr).map_err(|e| format!("{}: {e}", q.name))
        }
        // on a `roemer cce` output: the growth of Re h20 between the windows `early` and `late` (default [−50, −40]
        // and [70, 80]) about the peak of |h22|, divided by the same growth of a stored reference (its strain in units
        // of its mass, ours divided by `mass`)
        "memory_growth_ratio" => {
            let mass = f("mass")?;
            let (u, h22) = cce_mode(o, "strain", "l2m2", mass)?;
            let (_, h20) = cce_mode(o, "strain", "l2m0", mass)?;
            let (ur, h22r) = reference_mode(&base.join(s("reference_data")?), "h22")?;
            let (_, h20r) = reference_mode(&base.join(s("reference_data")?), "h20")?;
            let amp = |x: &[(f64, f64)]| -> Vec<f64> { x.iter().map(|v| v.0.hypot(v.1)).collect() };
            let (p, _) = fitted_peak(&u, &amp(&h22), 4.0).ok_or(format!("{}: no peak of h22", q.name))?;
            let (pr, _) = fitted_peak(&ur, &amp(&h22r), 4.0).ok_or(format!("{}: no peak of the reference's h22", q.name))?;
            let (early, late) = (pair("early", [-50.0, -40.0])?, pair("late", [70.0, 80.0])?);
            let ours: Vec<(f64, f64)> = h20.iter().map(|v| (v.0 / mass, v.1 / mass)).collect();
            let d = growth(&u, &ours, p, early, late).map_err(|e| format!("{}: {e}", q.name))?;
            let dr = growth(&ur, &h20r, pr, early, late).map_err(|e| format!("{}: reference: {e}", q.name))?;
            Ok(d / dr)
        }
        // the damped wave fitted to a mode from 20 to 50 after its largest value at t ≥ radius (`ringing`): its frequency, or its damping
        "ringdown_frequency" | "ringdown_damping" => {
            let (w, g) = ringing(&col(s("series")?, s("column")?)?, f("radius")?).map_err(|e| format!("{}: {e}", q.name))?;
            Ok(if q.measure == "ringdown_frequency" { w } else { g })
        }
        // the energy radiated by a head-on collision, in l = 2, 3 and 4, at infinity (`head_on_energy`)
        "head_on_energy" => {
            let radii: Vec<f64> = q.table.get("radii").and_then(|v| v.as_array()).ok_or(format!("{}: needs radii", q.name))?.iter().filter_map(|v| v.as_float()).collect();
            head_on_energy(o, s("series")?, &radii).map_err(|e| format!("{}: {e}", q.name))
        }
        // a hole at rest, from the last output of the plane z = 0 of one box round it (`Shape`)
        "hole_throat" | "hole_lapse" | "hole_curvature" => {
            let h5 = h5.ok_or(format!("{}: no output file whose fields could be read", q.name))?;
            let shape = settled_hole(o, h5).map_err(|e| format!("{}: {e}", q.name))?;
            Ok(match q.measure.as_str() {
                "hole_throat" => shape.throat,
                "hole_lapse" => shape.lapse,
                _ => shape.curvature,
            })
        }
        m => Err(format!("{}: unknown measure '{m}'", q.name)),
    }
}

/// The abscissa of the vertex of the parabola through three points (any spacing).
fn parabola_vertex(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> f64 {
    let (x1, y1, x2, y2, x3, y3) = (a.0, a.1, b.0, b.1, c.0, c.1);
    let num = (x2 - x1).powi(2) * (y2 - y3) - (x2 - x3).powi(2) * (y2 - y1);
    let den = (x2 - x1) * (y2 - y3) - (x2 - x3) * (y2 - y1);
    x2 - 0.5 * num / den
}

/// One line of the result table.
#[derive(Clone, Debug)]
struct Row {
    case: String,
    quantity: String,
    reference: Option<f64>,
    proposed: Option<f64>,
    value: Result<f64, String>,
    tolerance: f64,
    relative: bool,
    /// The reference is a paper's number (key `paper`): kept when recording.
    paper: bool,
}

impl Row {
    /// Within tolerance (false for a failed measurement or a missing reference).
    fn ok(&self) -> bool {
        match (self.reference, &self.value) {
            (Some(r), Ok(v)) => v.is_finite() && (v - r).abs() <= if self.relative { self.tolerance * r.abs() } else { self.tolerance },
            _ => false,
        }
    }
}

fn table(rows: &[Row]) -> String {
    let mut s = format!("{:<28} {:>24} {:>24} {:>11} {:>13} {}\n", "quantity", "reference", "value", "difference", "tolerance", "ok");
    for r in rows {
        let q = format!("{}.{}", r.case, r.quantity);
        // a proposed value stands in (marked ~) while the reference is to be recorded
        let refs = match (r.reference, r.proposed) {
            (Some(v), _) => format!("{v}"),
            (None, Some(p)) => format!("~{p}"),
            (None, None) => "to be recorded".into(),
        };
        let (val, diff) = match (&r.value, r.reference.or(r.proposed)) {
            (Ok(v), Some(rf)) => (format!("{v}"), format!("{:.2e}", if r.relative { (v - rf) / rf.abs().max(f64::MIN_POSITIVE) } else { v - rf })),
            (Ok(v), None) => (format!("{v}"), "-".into()),
            (Err(e), _) => (format!("ERROR: {e}"), "-".into()),
        };
        let tol = format!("{:.0e} {}", r.tolerance, if r.relative { "rel" } else { "abs" });
        let ok = if r.ok() { "ok" } else if r.reference.is_none() && r.value.is_ok() { "NEW" } else { "FAIL" };
        s += &format!("{q:<28} {refs:>24} {val:>24} {diff:>11} {tol:>13} {ok}\n");
    }
    s
}

/// Write `values` (case → quantity → value) as the references of the file's text, keeping everything else
/// (comments, definitions, tolerances) as it is.
fn record(text: &str, values: &BTreeMap<(String, String), f64>) -> Result<String, String> {
    let (mut case, mut quantity, mut in_quantity) = (String::new(), String::new(), false);
    let mut done = 0;
    let mut out = String::new();
    for line in text.lines() {
        let t = line.trim();
        if t.starts_with("[[case]]") {
            in_quantity = false;
            case.clear();
        } else if t.starts_with("[[case.quantity]]") {
            in_quantity = true;
            quantity.clear();
        } else if t.starts_with('[') {
            in_quantity = false;
        } else if let Some(v) = t.strip_prefix("name").map(str::trim_start).and_then(|r| r.strip_prefix('=')) {
            let v = v.trim().trim_matches('"').to_string();
            if in_quantity { quantity = v } else { case = v }
        } else if in_quantity && t.split('=').next().is_some_and(|k| k.trim() == "reference") {
            if let Some(v) = values.get(&(case.clone(), quantity.clone())) {
                let indent = &line[..line.len() - line.trim_start().len()];
                out += &format!("{indent}reference = {}\n", toml::Value::Float(*v));
                done += 1;
                continue;
            }
        }
        out += line;
        out.push('\n');
    }
    if done != values.len() {
        return Err(format!("recorded {done} of {} values: a quantity's `name` must come before its `reference`", values.len()));
    }
    Ok(out)
}

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

/// Run (or, with `outputs`, find) each case's output and measure its quantities.
fn evaluate(cases: &[Case], base: &Path, out_dir: &Path, outputs: &[PathBuf], log: &mut dyn FnMut(&str)) -> Vec<Row> {
    let mut rows = Vec::new();
    for c in cases {
        let run_file = base.join(&c.run_file);
        let stem = run_file.file_stem().and_then(|s| s.to_str()).unwrap_or("run").to_string();
        let started = std::time::Instant::now();
        let got: Result<(RunOutput, PathBuf), String> = (|| {
            let text = std::fs::read_to_string(&run_file).map_err(|e| format!("{}: {e}", run_file.display()))?;
            let kind = RunKind::of(&text).map_err(|e| format!("{}: {e}", run_file.display()))?;
            if c.gpu != (kind.device() == "gpu") {
                return Err(format!("the reference says gpu = {}, the run file [device] kind = \"{}\"", c.gpu, kind.device()));
            }
            let path = if outputs.is_empty() {
                let dir = out_dir.join(&c.name);
                if dir.exists() {
                    std::fs::remove_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
                }
                log(&format!("== {}: running {} into {}", c.name, run_file.display(), dir.display()));
                let r = match &kind {
                    RunKind::Main(rf) => roemer::cli::run_file(rf, &text, &stem, &dir, |l| log(l)).map_err(|e| e.message().to_string()),
                    RunKind::Sgb(_) => roemer::cli::run_sgb(&text, &stem, &dir, None, |l| log(l)).map_err(Into::into),
                    RunKind::Gh(_) => roemer::cli::run_gh(&text, &stem, &dir, None, |l| log(l)).map_err(Into::into),
                };
                match (r, c.end.as_str()) {
                    (Ok(()), "completed") => {}
                    (Err(e), "non-finite") if e.starts_with("non-finite state") => log(&format!("== {}: ended as expected: {e}", c.name)),
                    (Ok(()), _) => return Err("the run completed, but the reference expects a non-finite end".into()),
                    (Err(e), _) => return Err(format!("the run failed: {e}")),
                }
                dir.join(format!("{stem}.h5"))
            } else {
                outputs.iter().map(|d| d.join(format!("{stem}.h5"))).find(|p| p.exists()).ok_or(format!("{stem}.h5 in none of the output folders"))?
            };
            let o = RunOutput::read(&path)?;
            log(&format!(
                "== {}: {} ({}; version {}, git {}; {:.0} s)",
                c.name,
                path.display(),
                o.attr("result").unwrap_or("no result attribute"),
                o.attr("version").unwrap_or("?"),
                o.attr("git_commit").unwrap_or("?"),
                started.elapsed().as_secs_f64()
            ));
            let result = o.attr("result").unwrap_or("");
            let ended_ok = if c.end == "completed" { result.starts_with("completed") } else { result.starts_with("non-finite") };
            if !ended_ok {
                return Err(format!("the output's result is '{result}', the reference expects end = \"{}\"", c.end));
            }
            Ok((o, path))
        })();
        // derived outputs (roemer cce) go beside the case's run
        let work = out_dir.join(&c.name).join("derived");
        let mut cx = Cx::new(got.as_ref().ok().map(|g| g.1.as_path()), &work, base);
        for q in &c.quantities {
            let value = match &got {
                Ok((o, _)) => {
                    let t = std::time::Instant::now();
                    let v = measure(o, q, &mut cx);
                    if t.elapsed().as_secs() >= 10 {
                        log(&format!("== {}: {} measured in {:.0} s", c.name, q.name, t.elapsed().as_secs_f64()));
                    }
                    v
                }
                Err(e) => Err(e.clone()),
            };
            rows.push(Row { case: c.name.clone(), quantity: q.name.clone(), reference: q.reference, proposed: q.proposed, value, tolerance: q.tolerance, relative: q.relative, paper: q.table.contains_key("paper") });
        }
    }
    rows
}

/// The comparison's verdict: Ok, or the reasons it fails. With `record`, the reference file is rewritten with
/// every measured value (except the papers' numbers, key `paper`, which stay) and only failed measurements fail.
fn verdict(rows: &[Row], reference_path: &Path, record_values: bool) -> Result<(), String> {
    let errors: Vec<String> = rows.iter().filter_map(|r| r.value.as_ref().err().map(|e| format!("{}.{}: {e}", r.case, r.quantity))).collect();
    if record_values {
        let values: BTreeMap<(String, String), f64> = rows.iter().filter(|r| !r.paper).filter_map(|r| r.value.as_ref().ok().map(|v| ((r.case.clone(), r.quantity.clone()), *v))).collect();
        let text = std::fs::read_to_string(reference_path).map_err(|e| e.to_string())?;
        std::fs::write(reference_path, record(&text, &values)?).map_err(|e| e.to_string())?;
        println!("recorded {} values into {}", values.len(), reference_path.display());
        return if errors.is_empty() { Ok(()) } else { Err(errors.join("\n")) };
    }
    let missing: Vec<String> = rows.iter().filter(|r| r.reference.is_none()).map(|r| format!("{}.{}", r.case, r.quantity)).collect();
    let failed: Vec<String> = rows.iter().filter(|r| r.reference.is_some() && !r.ok()).map(|r| format!("{}.{}", r.case, r.quantity)).collect();
    let mut why = errors;
    if !failed.is_empty() {
        why.push(format!("outside tolerance or not measured: {}", failed.join(", ")));
    }
    if !missing.is_empty() {
        why.push(format!("no reference yet (record with NR_REGRESSION_RECORD=1 after checking the values): {}", missing.join(", ")));
    }
    if why.is_empty() { Ok(()) } else { Err(why.join("\n")) }
}

/// The quantities that 0.15 changes on purpose (keys `expected_0_15` and `expected_0_15_tolerance`, relative) against their
/// predictions: a line for each, and the names of those measured outside.
fn predictions(cases: &[Case], rows: &[Row]) -> (Vec<String>, Vec<String>) {
    let (mut lines, mut outside) = (Vec::new(), Vec::new());
    for (c, q) in cases.iter().flat_map(|c| c.quantities.iter().map(move |q| (c, q))) {
        let num = |k: &str| q.table.get(k).and_then(|v| v.as_float());
        let Some(want) = num("expected_0_15") else { continue };
        let tolerance = num("expected_0_15_tolerance").unwrap_or_else(|| panic!("{}.{}: expected_0_15 without its tolerance", c.name, q.name));
        let Some(Ok(v)) = rows.iter().find(|r| r.case == c.name && r.quantity == q.name).map(|r| &r.value) else { continue };
        let inside = (v / want - 1.0).abs() <= tolerance;
        lines.push(format!("{}.{}: {v:e}, predicted for 0.15 {want:e} ± {} %: {}", c.name, q.name, 100.0 * tolerance, if inside { "inside" } else { "OUTSIDE" }));
        if !inside {
            outside.push(format!("{}.{}", c.name, q.name));
        }
    }
    (lines, outside)
}

/// The predictions in the reference file are read, and a value beside its prediction is named.
#[test]
fn predictions_name_what_lies_outside() {
    let cases = parse_reference(&std::fs::read_to_string(repo().join("benchmarks/regression/reference.toml")).unwrap()).unwrap();
    let rows = |factor: f64| -> Vec<Row> {
        let mut out = Vec::new();
        for (c, q) in cases.iter().flat_map(|c| c.quantities.iter().map(move |q| (c, q))) {
            let Some(want) = q.table.get("expected_0_15").and_then(|v| v.as_float()) else { continue };
            out.push(Row { case: c.name.clone(), quantity: q.name.clone(), reference: q.reference, proposed: q.proposed, value: Ok(want * factor), tolerance: q.tolerance, relative: q.relative, paper: false });
        }
        out
    };
    let n = rows(1.0).len();
    let (lines, outside) = predictions(&cases, &rows(1.0));
    assert!(lines.len() == n && outside.is_empty());
    assert_eq!(predictions(&cases, &rows(1.05)).1.len(), n);
}

#[test]
#[ignore = "release integration test: about 5 hours on an RTX 4090; see benchmarks/regression/run.sh"]
fn release_regression() {
    let base = repo();
    let reference_path = base.join("benchmarks/regression/reference.toml");
    let text = std::fs::read_to_string(&reference_path).unwrap();
    let mut cases = parse_reference(&text).unwrap();
    if let Ok(sel) = std::env::var("NR_REGRESSION_CASES") {
        let want: Vec<&str> = sel.split(',').map(str::trim).filter(|s| !s.is_empty()).collect();
        for w in &want {
            assert!(cases.iter().any(|c| c.name == *w), "NR_REGRESSION_CASES: no case '{w}' (cases: {})", cases.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "));
        }
        cases.retain(|c| want.contains(&c.name.as_str()));
    }
    // relative folders are taken from the repository's root (cargo runs tests in the package's folder)
    let outputs: Vec<PathBuf> = std::env::var("NR_REGRESSION_OUTPUTS").map(|v| std::env::split_paths(&v).map(|p| base.join(p)).collect()).unwrap_or_default();
    if outputs.is_empty() && cases.iter().any(|c| c.gpu) {
        assert!(
            roemer_gpu::gpu_available(),
            "the release integration test runs its cases on the GPU, and no GPU device can be opened here (build with the backend of this machine; run it on the RTX 4090)"
        );
    }
    let stamp = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let out_dir = std::env::var_os("NR_REGRESSION_OUT").map(|p| base.join(p)).unwrap_or_else(|| base.join(format!("target/release-regression/{stamp}")));
    let record_values = std::env::var("NR_REGRESSION_RECORD").is_ok_and(|v| v == "1");
    println!("release integration test: cases {}; {}", cases.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "), if outputs.is_empty() { format!("outputs into {}", out_dir.display()) } else { "measuring existing outputs".into() });
    let rows = evaluate(&cases, &base, &out_dir, &outputs, &mut |l| println!("{l}"));
    println!("\n{}", table(&rows));
    let (lines, outside) = predictions(&cases, &rows);
    lines.iter().for_each(|l| println!("{l}"));
    assert!(!record_values || outside.is_empty(), "nothing recorded: outside their predictions for 0.15, for the Author to decide: {}", outside.join(", "));
    if let Err(e) = verdict(&rows, &reference_path, record_values) {
        panic!("release integration test failed:\n{e}");
    }
    println!("release integration test: {}", if record_values { "references recorded" } else { "all quantities within tolerance" });
}

/// The plumbing on a run of a few steps on the processor: running a run file with the roemer program's library, every
/// measure, the table, recording the references into a file that keeps its comments, the comparison passing on
/// a second run and failing on a changed reference, a missing reference and an unexpected end.
#[test]
fn plumbing_on_a_tiny_cpu_run() {
    let dir = std::env::temp_dir().join(format!("nr_release_regression_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let run = "format = 4\n\
        defaults = \"0.16\"\n\
        system = \"vacuum\"\n\
        [grid]\n\
        spacing = 0.4\n\
        points = 25\n\
        levels = 3\n\
        [initial_data]\n\
        kind = \"punctures\"\n\
        [[initial_data.puncture]]\n\
        bare_mass = 1.0\n\
        position = [0.05, 0.05, 0.05]\n\
        [gauge]\n\
        eta = 2.0\n\
        [evolution]\n\
        t_end = 2.4\n\
        [evolution.damping]\n\
        kappa1 = 0.02\n\
        [[observe]]\n\
        kind = \"horizon\"\n\
        every = 0.4\n\
        body = 1\n\
        level = 2\n\
        r0 = 0.55\n\
        l_max = 2\n\
        [[observe]]\n\
        kind = \"track\"\n\
        every = 0.2\n\
        [[observe]]\n\
        kind = \"waves\"\n\
        every = 0.1\n\
        radii = [1.5, 1.8]\n\
        l_max = 2\n";
    std::fs::write(dir.join("tiny.toml"), run).unwrap();
    let q = |name: &str, measure: &str, keys: &str| format!("[[case.quantity]]\nname = \"{name}\"\nmeasure = \"{measure}\"\n{keys}\n# the value\nreference = \"to be recorded\"\ntolerance = 1e-12\n\n");
    let reference = format!(
        "# a comment that recording keeps\n[[case]]\nname = \"tiny\"\nrun_file = \"tiny.toml\"\ngpu = false\n\n{}{}{}{}{}{}{}",
        q("m_mean", "mean_after", "series = \"horizon\"\ncolumn = \"M_irr\"\nt_min = 0.8"),
        q("first", "first_finite", "series = \"horizon\"\ncolumn = \"M_irr\""),
        q("m_last", "last_finite", "series = \"horizon\"\ncolumn = \"M_irr\""),
        q("x_at", "value_at", "series = \"track\"\ncolumn = \"x1\"\nt = 1.0"),
        q("end", "end_time", "series = \"track\""),
        q("e_rad", "waves_extrapolated_energy", "mass = 1.0\norder = 1"),
        q("j_rad", "waves_extrapolated_jz", "mass = 1.0\norder = 1").replace("tolerance = 1e-12", "tolerance = 1e-30\ntolerance_kind = \"absolute\""),
    );
    let ref_path = dir.join("reference.toml");
    std::fs::write(&ref_path, &reference).unwrap();
    let mut log = |l: &str| println!("{l}");

    // first run: nothing recorded yet, so the verdict fails and names the missing references
    let cases = parse_reference(&reference).unwrap();
    assert!(cases[0].quantities.iter().all(|q| q.reference.is_none()));
    let rows = evaluate(&cases, &dir, &dir.join("out1"), &[], &mut log);
    println!("{}", table(&rows));
    for r in &rows {
        assert!(r.value.as_ref().is_ok_and(|v| v.is_finite()), "{}: {:?}", r.quantity, r.value);
    }
    let v = |name: &str| rows.iter().find(|r| r.quantity == name).unwrap().value.clone().unwrap();
    // the horizon observer samples every 0.4
    assert!(v("first") >= 0.0 && v("first") < 2.4 && (v("first") / 0.4 - (v("first") / 0.4).round()).abs() < 1e-9);
    assert!((v("end") - 2.4).abs() < 1e-9);
    assert!(v("m_mean") > 0.5 && v("m_mean") < 1.5 && v("m_last") > 0.5);
    // the waves measures are `roemer waves`: the same numbers as the library function on the same file
    let o = RunOutput::read(&dir.join("out1/tiny/tiny.h5")).unwrap();
    let a = roemer_core::analysis::waveforms::analyse(o.series("waves").unwrap(), roemer_core::analysis::psi4::Psi4Vectors::of(&o).unwrap(), 1.0, 1, None).unwrap();
    assert_eq!(v("e_rad"), a.extrapolated.as_ref().unwrap().e_rad);
    assert_eq!(v("j_rad"), a.extrapolated.as_ref().unwrap().j_z);
    let e = verdict(&rows, &ref_path, false).unwrap_err();
    assert!(e.contains("no reference yet") && e.contains("tiny.e_rad"), "{e}");

    // record: every reference written, the comments and the rest of the file kept
    verdict(&rows, &ref_path, true).unwrap();
    let recorded = std::fs::read_to_string(&ref_path).unwrap();
    assert!(recorded.starts_with("# a comment that recording keeps\n") && recorded.contains("# the value\nreference = "));
    assert_eq!(recorded.lines().count(), reference.lines().count());
    let cases = parse_reference(&recorded).unwrap();
    for (q, r) in cases[0].quantities.iter().zip(&rows) {
        assert_eq!(q.reference, Some(*r.value.as_ref().unwrap()), "{}", q.name);
    }

    // a second run into a fresh folder: the processor with the same thread count reproduces it within 1e-12
    let rows2 = evaluate(&cases, &dir, &dir.join("out2"), &[], &mut log);
    println!("{}", table(&rows2));
    verdict(&rows2, &ref_path, false).unwrap();
    // measuring the existing output gives the same rows
    let rows3 = evaluate(&cases, &dir, &dir.join("unused"), &[dir.join("out2/tiny")], &mut log);
    assert!(rows3.iter().zip(&rows2).all(|(a, b)| a.value == b.value));

    // a changed reference fails, and the table says so
    let changed = recorded.replacen(&format!("reference = {}", toml::Value::Float(v("m_mean"))), &format!("reference = {}", toml::Value::Float(v("m_mean") * (1.0 + 1e-9))), 1);
    assert_ne!(changed, recorded);
    let cases_c = parse_reference(&changed).unwrap();
    let rows_c: Vec<Row> = rows2.iter().zip(&cases_c[0].quantities).map(|(r, q)| Row { reference: q.reference, ..r.clone() }).collect();
    let t = table(&rows_c);
    assert!(t.lines().any(|l| l.starts_with("tiny.m_mean") && l.ends_with("FAIL")), "{t}");
    let e = verdict(&rows_c, &ref_path, false).unwrap_err();
    assert!(e.contains("tiny.m_mean") && !e.contains("tiny.first"), "{e}");

    // an expected non-finite end that did not come is a failure of every quantity of the case
    let mut cases_n = cases.clone();
    cases_n[0].end = "non-finite".into();
    let rows_n = evaluate(&cases_n, &dir, &dir.join("unused"), &[dir.join("out2/tiny")], &mut log);
    assert!(rows_n.iter().all(|r| r.value.as_ref().is_err_and(|e| e.contains("non-finite"))));
    assert!(verdict(&rows_n, &ref_path, false).is_err());
    std::fs::remove_dir_all(&dir).ok();
}

/// peak_time: the vertex of the parabola through the largest sample and its neighbours, on uneven samples too.
#[test]
fn peak_time_of_a_sampled_pulse() {
    assert!((parabola_vertex((1.0, 0.0), (2.0, 1.0), (4.0, -3.0)) - 2.0).abs() < 1e-12);
    assert!((parabola_vertex((0.0, 3.0), (1.0, 4.0), (2.0, 3.0)) - 1.0).abs() < 1e-12);
    // |ψ| = 1 − (t − 5.3)², as re and im parts, sampled unevenly: the parabola is exact
    let mut o = RunOutput::new();
    o.declare("waves", &["t", "re", "im"]);
    for t in [2.5, 3.5, 4.0, 5.0, 5.7, 7.0, 8.0] {
        let a: f64 = 10.0 - (t - 5.3) * (t - 5.3);
        o.push("waves", &[t, 0.6 * a, 0.8 * a]);
    }
    let q = Quantity {
        name: "peak".into(),
        measure: "peak_time".into(),
        table: "series = \"waves\"\ncolumn = \"re\"\ncolumn_im = \"im\"".parse().unwrap(),
        reference: None,
        proposed: None,
        tolerance: 1e-6,
        relative: true,
    };
    let here = std::env::temp_dir();
    let mut cx = Cx::new(None, &here, &here);
    assert!((measure(&o, &q, &mut cx).unwrap() - 5.3).abs() < 1e-12);
    // peak_value: the parabola's value at the vertex, 10 (|ψ| at 5.3)
    let qv = Quantity { measure: "peak_value".into(), ..q.clone() };
    assert!((measure(&o, &qv, &mut cx).unwrap() - 10.0).abs() < 1e-12);
    // a maximum at the end of the series is refused
    let mut o2 = RunOutput::new();
    o2.declare("waves", &["t", "re", "im"]);
    for t in [0.0, 1.0, 2.0] {
        o2.push("waves", &[t, t, 0.0]);
    }
    assert!(measure(&o2, &q, &mut cx).is_err());
}

/// The repository's reference file parses, names existing run files, and every quantity has a measure this test
/// knows and a positive tolerance.
#[test]
fn the_reference_file_is_well_formed() {
    let base = repo();
    let cases = parse_reference(&std::fs::read_to_string(base.join("benchmarks/regression/reference.toml")).unwrap()).unwrap();
    assert!(cases.len() >= 3);
    for c in &cases {
        let text = std::fs::read_to_string(base.join(&c.run_file)).unwrap_or_else(|e| panic!("{}: {e}", c.run_file));
        let kind = RunKind::of(&text).unwrap_or_else(|e| panic!("{}: {e}", c.run_file));
        assert_eq!(c.gpu, kind.device() == "gpu", "{}", c.name);
        for q in &c.quantities {
            assert!(q.tolerance > 0.0, "{}.{}", c.name, q.name);
            assert!(MEASURES.contains(&q.measure.as_str()), "{}.{}: measure {}", c.name, q.name, q.measure);
            // a comparison with a paper names it and has the paper's number as its reference (D45)
            if q.name.contains("_vs_") {
                assert!(q.table.get("paper").and_then(|v| v.as_str()).is_some() && q.reference.is_some(), "{}.{}: a paper's comparison needs `paper` and a reference", c.name, q.name);
            }
            // stored reference data exist
            if let Some(p) = q.table.get("reference_data").and_then(|v| v.as_str()) {
                assert!(base.join(p).is_file(), "{}.{}: {p}", c.name, q.name);
            }
        }
    }
}

/// A quantity of the given measure and keys (for the tests of the measures).
fn quantity(measure: &str, keys: &str) -> Quantity {
    Quantity { name: measure.into(), measure: measure.into(), table: keys.parse().unwrap(), reference: None, proposed: None, tolerance: 1e-6, relative: true }
}

/// max_value, attribute, `t_max`, and the spectrum measures on a written spectrum.
#[test]
fn measures_on_series_attributes_and_spectra() {
    let here = std::env::temp_dir();
    let mut cx = Cx::new(None, &here, &here);
    let mut o = RunOutput::new();
    o.declare("h", &["t", "phi"]);
    for (t, v) in [(0.0, 0.0), (1.0, 0.3), (2.0, f64::NAN), (3.0, 0.2), (4.0, 0.5)] {
        o.push("h", &[t, v]);
    }
    o.set_attr("memory.dh20", "0.0617");
    let m = |o: &RunOutput, q: &Quantity, cx: &mut Cx| measure(o, q, cx).unwrap();
    assert_eq!(m(&o, &quantity("max_value", "series = \"h\"\ncolumn = \"phi\""), &mut cx), 0.5);
    assert_eq!(m(&o, &quantity("max_value", "series = \"h\"\ncolumn = \"phi\"\nt_max = 3.0"), &mut cx), 0.3);
    assert_eq!(m(&o, &quantity("last_finite", "series = \"h\"\ncolumn = \"phi\"\nt_max = 2.5"), &mut cx), 0.3);
    assert_eq!(m(&o, &quantity("end_time", "series = \"h\"\nt_max = 3.5"), &mut cx), 3.0);
    assert!((m(&o, &quantity("mean_after", "series = \"h\"\ncolumn = \"phi\"\nt_min = 1.0\nt_max = 3.0"), &mut cx) - 0.25).abs() < 1e-15);
    assert_eq!(m(&o, &quantity("attribute", "key = \"memory.dh20\""), &mut cx), 0.0617);
    assert!(measure(&o, &quantity("attribute", "key = \"memory.dh22\""), &mut cx).is_err());
    // a spectrum of 8 shells (k = 2, 4, …, 16): two rows, the peak of the last below k_max at shell 3 (k = 6)
    let mut s = RunOutput::new();
    let cols: Vec<String> = ["t", "a_V", "H_V"].iter().map(|c| c.to_string()).chain((1..=8).map(|b| format!("omega_{b}"))).collect();
    s.declare("gw_spectrum", &cols.iter().map(String::as_str).collect::<Vec<_>>());
    s.declare("gw_spectrum_k", &["k_1", "k_2", "k_3", "k_4", "k_5", "k_6", "k_7", "k_8"]);
    s.push("gw_spectrum_k", &[2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0]);
    s.push("gw_spectrum", &[0.5, 1.0, 1.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0]);
    s.push("gw_spectrum", &[1.0, 1.0, 1.0, 1e-6, 2e-6, 4e-6, 3e-6, 1e-6, 1e-7, 5e-6, 1e-7]);
    let q = |m: &str| quantity(m, "k_max = 14.0\nscale = 1e-6\nk_unit = 4.0");
    assert!((m(&s, &q("spectrum_peak"), &mut cx) - 4.0).abs() < 1e-12);
    assert_eq!(m(&s, &q("spectrum_peak_k"), &mut cx), 1.5);
    // with k_max above shell 7 its value counts; with t_max the first row
    assert!((m(&s, &quantity("spectrum_peak", "k_max = 20.0\nscale = 1e-6"), &mut cx) - 5.0).abs() < 1e-12);
    assert_eq!(m(&s, &quantity("spectrum_peak", "k_max = 20.0\nscale = 1.0\nt_max = 0.7"), &mut cx), 9.0);
}

/// The CCE comparison's measures on the stored excerpt of SXS:BBH_ExtCCE:0001 against itself, dressed as an output of
/// `roemer cce` (mass 1.01, another time origin, a phase, a constant in h20): mismatch zero and memory ratio one; and
/// on a changed copy the change shows.
#[test]
fn cce_comparison_measures_on_the_reference_itself() {
    let base = repo();
    let data = "solver/tests/fixtures/sxs_extcce0001_memory_excerpt.csv";
    let (u, n22) = reference_mode(&base.join(data), "N_l2m2").unwrap();
    let (_, h22) = reference_mode(&base.join(data), "h22").unwrap();
    let (_, h20) = reference_mode(&base.join(data), "h20").unwrap();
    let mass = 1.01;
    let output = |news_scale: &dyn Fn(f64) -> f64, h20_scale: f64| -> RunOutput {
        let mut o = RunOutput::new();
        let cols = ["u", "l2m0_re", "l2m0_im", "l2m2_re", "l2m2_im"];
        o.declare("strain", &cols);
        o.declare("news", &cols);
        let (c, s) = (0.7f64.cos(), 0.7f64.sin());
        for k in 0..u.len() {
            let t = (u[k] + 200.0) * mass;
            let rot = |v: (f64, f64)| (c * v.0 - s * v.1, s * v.0 + c * v.1);
            let (a, b) = rot(h22[k]);
            o.push("strain", &[t, mass * (h20_scale * h20[k].0 + 0.03), 0.0, mass * a, mass * b]);
            let (a, b) = rot(n22[k]);
            let f = news_scale(u[k]);
            o.push("news", &[t, 0.0, 0.0, f * a, f * b]);
        }
        o
    };
    let here = std::env::temp_dir();
    let mut cx = Cx::new(None, &here, &base);
    let keys = format!("reference_data = \"{data}\"\nmass = {mass}");
    let (qn, qm) = (quantity("news_mismatch", &keys), quantity("memory_growth_ratio", &keys));
    let same = output(&|_| 1.0, 1.0);
    let mn = measure(&same, &qn, &mut cx).unwrap();
    let mm = measure(&same, &qm, &mut cx).unwrap();
    println!("against itself: news mismatch {mn:.3e}, memory ratio {mm}");
    assert!(mn.abs() < 1e-9, "{mn}");
    assert!((mm - 1.0).abs() < 1e-9, "{mm}");
    // a news whose amplitude rises by 30 % across the window: a mismatch of about 5e-4 (10 % gives 6e-5, of the order of
    // the judged mismatches); h20 grown 0.9 times
    let changed = output(&|t| 1.0 + 0.3 * (t + 50.0) / 130.0, 0.9);
    let mn = measure(&changed, &qn, &mut cx).unwrap();
    let mm = measure(&changed, &qm, &mut cx).unwrap();
    println!("changed: news mismatch {mn:.3e}, memory ratio {mm}");
    assert!(mn > 1e-4 && mn < 1e-2, "{mn}");
    assert!((mm - 0.9).abs() < 1e-9, "{mm}");
    // a window the reference does not cover is refused
    let wide = quantity("news_mismatch", &format!("{keys}\nwindow = [-60.0, 80.0]"));
    assert!(measure(&same, &wide, &mut cx).is_err());
}

/// The other kinds of run file through the test's running and measuring, on the processor: scalar–Gauss–Bonnet, a
/// cosmological run with its spectrum, and `roemer cce` on a run's worldtube record (`cce = …`, made once).
#[test]
fn plumbing_of_the_other_run_kinds() {
    let dir = std::env::temp_dir().join(format!("nr_release_regression_kinds_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let sgb = "format = 4\n\
        defaults = \"0.16\"\n\
        system = \"scalar_gauss_bonnet\"\n\
        [grid]\n\
        spacing = 0.4\n\
        points = 33\n\
        levels = 2\n\
        [scalar_gauss_bonnet]\n\
        lambda = 0.01\n\
        switch_off = [1.4, 1.9]\n\
        [initial_data]\n\
        kind = \"kerr_schild\"\n\
        mass = 1.0\n\
        [evolution]\n\
        t_end = 1.0\n\
        [[excision]]\n\
        body = 1\n\
        radius = 1.1\n\
        [[observe]]\n\
        kind = \"horizon\"\n\
        every = 0.5\n";
    let cosmo = "format = 4\n\
        defaults = \"0.16\"\n\
        system = \"cosmology\"\n\
        [grid]\n\
        points = 10\n\
        spacing = 0.6283185307179586\n\
        [boundary]\n\
        kind = \"periodic\"\n\
        [initial_data]\n\
        kind = \"curvature_perturbation\"\n\
        a_zeta = 1e-3\n\
        sigma = 0.3\n\
        k_star = 1.0\n\
        h0 = 5.0\n\
        seed = 4\n\
        [evolution]\n\
        t_end = 0.4\n\
        dissipation = 0.0\n\
        formulation = \"bssn\"\n\
        [[observe]]\n\
        kind = \"gw_spectrum\"\n\
        every = 0.1\n\
        [[observe]]\n\
        kind = \"flrw\"\n\
        every = 0.05\n";
    let wt = "format = 4\n\
        defaults = \"0.16\"\n\
        system = \"vacuum\"\n\
        [grid]\n\
        spacing = 0.5\n\
        points = 33\n\
        [initial_data]\n\
        kind = \"punctures\"\n\
        [[initial_data.puncture]]\n\
        bare_mass = 0.5\n\
        position = [0.0, 0.0, 0.125]\n\
        [gauge]\n\
        initial = \"pre_collapsed\"\n\
        eta = 2.0\n\
        [evolution]\n\
        t_end = 2.0\n\
        [evolution.damping]\n\
        kappa1 = 0.02\n\
        [[observe]]\n\
        kind = \"cce_worldtube\"\n\
        every = 0.125\n\
        radius = 6.0\n\
        l_max = 4\n";
    for (f, t) in [("sgb.toml", sgb), ("cosmo.toml", cosmo), ("wt.toml", wt)] {
        std::fs::write(dir.join(f), t).unwrap();
    }
    let q = |name: &str, measure: &str, keys: &str| format!("[[case.quantity]]\nname = \"{name}\"\nmeasure = \"{measure}\"\n{keys}\nreference = \"to be recorded\"\ntolerance = 1e-12\n\n");
    let cce = "cce = \"cce_worldtube\"\ncce_args = [\"--l-max\", \"6\", \"--radial\", \"6\", \"--dt\", \"0.125\"]";
    let reference = format!(
        "[[case]]\nname = \"sgb\"\nrun_file = \"sgb.toml\"\ngpu = false\n\n{}{}[[case]]\nname = \"cosmo\"\nrun_file = \"cosmo.toml\"\ngpu = false\n\n{}{}[[case]]\nname = \"wt\"\nrun_file = \"wt.toml\"\ngpu = false\n\n{}{}",
        q("phi", "last_finite", "series = \"horizon\"\ncolumn = \"phi\""),
        q("end", "end_time", "series = \"horizon\""),
        q("peak", "spectrum_peak", "k_max = 3.0\nscale = 1e-6"),
        q("peak_k", "spectrum_peak_k", "k_max = 3.0\nk_unit = 1.0"),
        q("u_end", "end_time", &format!("{cce}\nseries = \"news\"")),
        q("h22_last", "last_finite", &format!("{cce}\nseries = \"strain\"\ncolumn = \"l2m2_re\"")),
    );
    let cases = parse_reference(&reference).unwrap();
    let rows = evaluate(&cases, &dir, &dir.join("out"), &[], &mut |l| println!("{l}"));
    println!("{}", table(&rows));
    for r in &rows {
        assert!(r.value.as_ref().is_ok_and(|v| v.is_finite()), "{}.{}: {:?}", r.case, r.quantity, r.value);
    }
    let v = |c: &str, name: &str| rows.iter().find(|r| r.case == c && r.quantity == name).unwrap().value.clone().unwrap();
    // the scalar grows on the horizon from zero, of the order of λ; the run ends at t_end
    assert!(v("sgb", "phi") > 1e-4 && v("sgb", "phi") < 0.02 && (v("sgb", "end") - 1.0).abs() < 1e-9);
    // the spectrum's shells are k = 1, 2, … (L = 2π): the peak below k_max = 3 is at shell 1 or 2
    assert!(v("cosmo", "peak") > 0.0 && [1.0, 2.0].contains(&v("cosmo", "peak_k")));
    // recording keeps a paper's number (key `paper`) and writes the others
    let ref_path = dir.join("reference.toml");
    let with_paper = format!("{reference}[[case.quantity]]\nname = \"u_end_vs_paper\"\nmeasure = \"end_time\"\n{cce}\nseries = \"news\"\npaper = \"a paper, Fig. 1\"\nreference = 2.5\ntolerance = 1.0\ntolerance_kind = \"absolute\"\n");
    std::fs::write(&ref_path, &with_paper).unwrap();
    let cases = parse_reference(&with_paper).unwrap();
    let rows = evaluate(&cases[2..], &dir, &dir.join("out"), &[dir.join("out/wt")], &mut |l| println!("{l}"));
    verdict(&rows, &ref_path, true).unwrap();
    let recorded = parse_reference(&std::fs::read_to_string(&ref_path).unwrap()).unwrap();
    let q = |name: &str| recorded[2].quantities.iter().find(|q| q.name == name).unwrap().reference;
    assert_eq!(q("u_end_vs_paper"), Some(2.5));
    assert_eq!(q("u_end"), Some(v("wt", "u_end")));
    // roemer cce ran once for both quantities, into the case's folder
    let made: Vec<_> = std::fs::read_dir(dir.join("out/wt/derived")).unwrap().filter_map(|e| e.ok()).collect();
    assert_eq!(made.len(), 1, "{made:?}");
    assert!(v("wt", "u_end") > 1.0);
    std::fs::remove_dir_all(&dir).ok();
}

/// A quantity of the repository's reference file.
fn on_record(case: &str, name: &str) -> Quantity {
    let cases = parse_reference(&std::fs::read_to_string(repo().join("benchmarks/regression/reference.toml")).unwrap()).unwrap();
    cases.iter().find(|c| c.name == case).and_then(|c| c.quantities.iter().find(|q| q.name == name)).unwrap_or_else(|| panic!("no quantity {case}.{name}")).clone()
}

/// Whether the value meets the published number of that quantity within its criterion.
fn meets(q: &Quantity, value: f64) -> bool {
    let row = Row { case: String::new(), quantity: q.name.clone(), reference: q.reference, proposed: None, value: Ok(value), tolerance: q.tolerance, relative: q.relative, paper: true };
    row.ok()
}

const RINGING: [&str; 6] = ["frequency_r20_vs_leaver", "damping_r20_vs_leaver", "frequency_r25_vs_leaver", "damping_r25_vs_leaver", "frequency_r30_vs_leaver", "damping_r30_vs_leaver"];

/// The ringing after a head-on collision: the measure finds an invented damped wave, and gives on the record of 13 December 2026
/// (`benchmarks/results/black_holes/head_on_waves_far.h5`) what check 1 of `verification/new-checks-0.16` found, inside the criteria.
#[test]
fn ringing_of_an_invented_wave_and_of_the_record() {
    let wave: Vec<(f64, f64)> = (0..400).map(|i| 0.25 * i as f64).map(|t| (t, 0.01 * (-0.0890 * (t - 30.0).abs()).exp() * (0.3737 * (t - 30.0)).cos())).collect();
    let (w, g) = ringing(&wave, 20.0).unwrap();
    assert!((w - 0.3737).abs() < 1e-6 && (g - 0.0890).abs() < 1e-6, "{w}, {g}");
    assert!(ringing(&wave[..200], 20.0).is_err(), "a record that ends too early");
    let base = repo();
    let path = base.join("benchmarks/results/black_holes/head_on_waves_far.h5");
    let o = RunOutput::read(&path).unwrap();
    let mut cx = Cx::new(Some(&path), &base, &base);
    // to the four decimals of verification/new-checks-0.16/results/check1
    for (name, found) in RINGING.iter().zip([0.3721, 0.0846, 0.3726, 0.0919, 0.3723, 0.0843]) {
        let q = on_record("headon_ringing", name);
        let v = measure(&o, &q, &mut cx).unwrap();
        println!("{name}: {v:.5}, published {}", q.reference.unwrap());
        assert!((v - found).abs() < 6e-5, "{name}: {v}, the check found {found}");
        assert!(meets(&q, v), "{name}: {v}");
    }
}

/// The energy of a made-up wave of known energy that falls off as 1/R with a correction in 1/R², to the 1.5 % of
/// `verification/soft-checks/head-on-third/tools/judge.py --test`.
#[test]
fn head_on_energy_of_a_made_up_wave() {
    let radii = [40.0, 45.0, 50.0, 55.0, 60.0];
    let news = |u: f64| 3e-2 * (-((u - 76.0) / 9.0).powi(2)).exp() * (0.37 * (u - 76.0)).cos();
    let exact = (0..40000).map(|i| news(0.01 * i as f64).powi(2)).sum::<f64>() * 0.01 / (16.0 * std::f64::consts::PI) * (1.0 + 0.02 * 0.02);
    let mut o = RunOutput::new();
    let names: Vec<String> = radii.iter().flat_map(|r| [2, 3, 4].map(|l| format!("r{r}_l{l}m0_re"))).collect();
    o.declare("waves", &std::iter::once("t").chain(names.iter().map(String::as_str)).collect::<Vec<_>>());
    for i in 0..=160 {
        let t = 1.25 * i as f64;
        let mut row = vec![t];
        for r in radii {
            let areal = r * (1.0f64 + 0.5 / r).powi(2);
            let u = t - areal - 2.0 * (0.5 * areal - 1.0).ln();
            let psi = (news(u + 1e-3) - news(u - 1e-3)) / 2e-3 / areal * (1.0 + 2.0 / areal);
            row.extend([psi, 0.0, 0.02 * psi]);
        }
        o.push("waves", &row);
    }
    let e = head_on_energy(&o, "waves", &radii).unwrap() / exact;
    println!("energy of the made-up wave over the exact one: {e:.4}");
    assert!((e - 1.0).abs() < 0.015, "{e}");
}

#[path = "../../gpu/examples/shared/trumpet.rs"]
#[allow(dead_code)]
mod trumpet;

const SHAPE: [&str; 3] = ["throat_vs_hannam2008", "lapse_vs_hannam2008", "curvature_vs_hannam2008"];

/// The measure of a hole's final shape on the exact stationary slice, at the points that the run of the case `hole_shape` has in its finest box: the three
/// published numbers. And on a slice of another lapse it misses them.
#[test]
fn shape_of_the_exact_stationary_slice() {
    let slice = trumpet::Trumpet::isotropic();
    let h = 3.0 / 64.0;
    let shape = |lapse: f64| {
        let points: Vec<PlanePoint> = (0..65 * 65)
            .filter_map(|q| {
                let x = [(q % 65) as f64 * h - 1.5 - 0.5 * h, (q / 65) as f64 * h - 1.5 - 0.5 * h, -0.5 * h];
                let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
                let p = slice.at(r).unwrap();
                PlanePoint::new(x, lapse * p.alpha, (r / p.areal).powi(2), p.k(), [1.0, 0.0, 0.0, 1.0, 0.0, 1.0])
            })
            .collect();
        let s = Shape::from_points(&points).unwrap();
        [s.throat, s.lapse, s.curvature]
    };
    let quantities = SHAPE.map(|name| on_record("hole_shape", name));
    for (q, v) in quantities.iter().zip(shape(1.0)) {
        println!("{}: {v:.6}, published {}", q.name, q.reference.unwrap());
        // the cubic through the points inside the horizon puts the exact throat 0.13 % too low
        assert!((v / q.reference.unwrap() - 1.0).abs() < 0.2 * q.tolerance, "{}: {v}", q.name);
    }
    assert!(!meets(&quantities[1], shape(1.003)[1]));
}

/// The shape is read from a run's own files, with the hole from its track: the case's run file in small (two boxes, four steps on the processor). The hole
/// has not settled: lapse and K on the horizon are still near those of the start.
#[test]
fn the_shape_is_read_from_the_files_of_a_run() {
    let dir = std::env::temp_dir().join(format!("roemer_hole_shape_{}", std::process::id()));
    let mut text = std::fs::read_to_string(repo().join("verification/new-checks-0.16b/runs/trumpet_low.toml")).unwrap();
    for (from, to) in [
        ("spacing = 6.0", "spacing = 0.1875"),
        ("points = 65", "points = 33"),
        ("levels = 8\n", "levels = 2\n"),
        ("[0.0234375, 0.0234375, 0.0234375]", "[0.046875, 0.046875, 0.046875]"),
        ("t_end = 100.0", "t_end = 0.1875"),
        ("kind = \"gpu\"", "kind = \"cpu\""),
        ("every = 0.5", "every = 0.09375"),
        ("every = 10.0", "every = 0.1875"),
        ("levels = [8]", "levels = [2]"),
    ] {
        assert_eq!(text.matches(from).count(), 1, "{from}");
        text = text.replace(from, to);
    }
    let rf = roemer_core::run::runfile::parse(&text).unwrap();
    roemer::cli::run_file(&rf, &text, "hole", &dir, |l| println!("{l}")).unwrap();
    let h5 = dir.join("hole.h5");
    let o = RunOutput::read(&h5).unwrap();
    let mut cx = Cx::new(Some(&h5), &dir, &dir);
    let [throat, lapse, k] = SHAPE.map(|name| measure(&o, &on_record("hole_shape", name), &mut cx).unwrap());
    println!("throat {throat:.4}, lapse {lapse:.4}, K {k:.4}");
    // where the areal radius is 2 the start has the lapse 1/4 and K = 0; there is no throat with the lapse zero yet
    assert!((lapse - 0.25).abs() < 0.0125 && k.abs() < 0.05 && throat.is_finite(), "{throat}, {lapse}, {k}");
    std::fs::remove_dir_all(&dir).ok();
}
