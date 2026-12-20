//! The release integration test (roadmap 6r, user decision 13 Dec 2026): a few real simulations end to end — run
//! file, initial data, evolution on the GPU, refinement boxes moving and merging, horizon finder, wave extraction,
//! analysis — and their results compared with the reference values in `benchmarks/regression/reference.toml`.
//! It catches regressions that the unit tests cannot see. About 3 hours on an RTX 4090, so it is `#[ignore]`d:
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
//! the HDF5 output with the code paths of the tools (`numerical_relativity::analysis::waveforms::analyse` is `roemer waves`). The test that is
//! not ignored, `plumbing_on_a_tiny_cpu_run`, proves the running, measuring, comparing and recording on a run of
//! a few steps on the processor.
#![cfg(feature = "cli")]
use numerical_relativity::run::output::RunOutput;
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

/// The rows of `series` with column `column` as (t, value).
fn column(o: &RunOutput, series: &str, column: &str) -> Result<Vec<(f64, f64)>, String> {
    let s = o.series(series).ok_or(format!("no series '{series}'"))?;
    let k = s.columns.iter().position(|c| c == column).ok_or(format!("series '{series}' has no column '{column}' (columns: {})", s.columns.join(", ")))?;
    Ok(s.rows.iter().map(|r| (r[0], r[k])).collect())
}

/// Measure one quantity on a run's output.
fn measure(o: &RunOutput, q: &Quantity) -> Result<f64, String> {
    let s = |k: &str| q.table.get(k).and_then(|v| v.as_str()).ok_or(format!("{}: needs {k}", q.name));
    let f = |k: &str| q.table.get(k).and_then(|v| v.as_float().or_else(|| v.as_integer().map(|i| i as f64))).ok_or(format!("{}: needs {k}", q.name));
    match q.measure.as_str() {
        // the mean of the finite values at t ≥ t_min
        "mean_after" => {
            let t_min = f("t_min")?;
            let v: Vec<f64> = column(o, s("series")?, s("column")?)?.into_iter().filter(|(t, v)| *t >= t_min - 1e-9 && v.is_finite()).map(|p| p.1).collect();
            if v.is_empty() {
                return Err(format!("{}: no finite value at t ≥ {t_min}", q.name));
            }
            Ok(v.iter().sum::<f64>() / v.len() as f64)
        }
        // the first time the column is finite (e.g. a horizon found)
        "first_finite" => column(o, s("series")?, s("column")?)?.into_iter().find(|p| p.1.is_finite()).map(|p| p.0).ok_or(format!("{}: never finite", q.name)),
        // the last finite value
        "last_finite" => column(o, s("series")?, s("column")?)?.into_iter().rev().find(|p| p.1.is_finite()).map(|p| p.1).ok_or(format!("{}: never finite", q.name)),
        // the value at the sample nearest t (within half a sample interval)
        "value_at" => {
            let t = f("t")?;
            let c = column(o, s("series")?, s("column")?)?;
            let half = if c.len() > 1 { 0.5 * (c[1].0 - c[0].0).abs() } else { 0.0 };
            let p = c.iter().min_by(|a, b| (a.0 - t).abs().total_cmp(&(b.0 - t).abs())).ok_or(format!("{}: empty series", q.name))?;
            if (p.0 - t).abs() > half + 1e-9 {
                return Err(format!("{}: no sample at t = {t} (nearest {})", q.name, p.0));
            }
            Ok(p.1)
        }
        // the last sample time of the series (where the run ended)
        "end_time" => column(o, s("series")?, "t")?.last().map(|p| p.0).ok_or(format!("{}: empty series", q.name)),
        // the time of the maximum of |column + i column_im| on the samples as written: the vertex of the parabola
        // through the largest sample and its two neighbours
        "peak_time" => {
            let re = column(o, s("series")?, s("column")?)?;
            let im = column(o, s("series")?, s("column_im")?)?;
            let a: Vec<(f64, f64)> = re.iter().zip(&im).map(|(r, i)| (r.0, r.1.hypot(i.1))).collect();
            let k = (0..a.len()).filter(|&k| a[k].1.is_finite()).max_by(|&x, &y| a[x].1.total_cmp(&a[y].1)).ok_or(format!("{}: no finite sample", q.name))?;
            if k == 0 || k + 1 == a.len() {
                return Err(format!("{}: the maximum is at the end of the series (t = {})", q.name, a[k].0));
            }
            Ok(parabola_vertex(a[k - 1], a[k], a[k + 1]))
        }
        // `roemer waves FILE --mass M --order K [--series S]`: E_rad or J_z,rad extrapolated to infinity
        "waves_extrapolated_energy" | "waves_extrapolated_jz" => {
            let series = q.table.get("series").and_then(|v| v.as_str()).unwrap_or("waves");
            let order = q.table.get("order").and_then(|v| v.as_integer()).unwrap_or(2) as usize;
            let s = o.series(series).ok_or(format!("{}: no series '{series}'", q.name))?;
            let a = numerical_relativity::analysis::waveforms::analyse(s, f("mass")?, order, None)?;
            let x = a.extrapolated.ok_or(format!("{}: extrapolation of order {order} needs more radii", q.name))?;
            Ok(if q.measure == "waves_extrapolated_energy" { x.e_rad } else { x.j_z })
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
        let got: Result<RunOutput, String> = (|| {
            let text = std::fs::read_to_string(&run_file).map_err(|e| format!("{}: {e}", run_file.display()))?;
            let rf = numerical_relativity::run::runfile::parse(&text).map_err(|e| format!("{}: {e}", run_file.display()))?;
            if c.gpu != (rf.evolution.device == "gpu") {
                return Err(format!("the reference says gpu = {}, the run file device = \"{}\"", c.gpu, rf.evolution.device));
            }
            let path = if outputs.is_empty() {
                let dir = out_dir.join(&c.name);
                if dir.exists() {
                    std::fs::remove_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
                }
                log(&format!("== {}: running {} into {}", c.name, run_file.display(), dir.display()));
                let r = roemer::cli::run_format_2(&rf, &text, &stem, &dir, |l| log(l));
                match (r, c.end.as_str()) {
                    (Ok(()), "completed") => {}
                    (Err(e), "non-finite") if e.message().starts_with("non-finite state") => log(&format!("== {}: ended as expected: {e}", c.name)),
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
            Ok(o)
        })();
        for q in &c.quantities {
            let value = match &got {
                Ok(o) => measure(o, q),
                Err(e) => Err(e.clone()),
            };
            rows.push(Row { case: c.name.clone(), quantity: q.name.clone(), reference: q.reference, proposed: q.proposed, value, tolerance: q.tolerance, relative: q.relative });
        }
    }
    rows
}

/// The comparison's verdict: Ok, or the reasons it fails. With `record`, the reference file is rewritten with
/// every measured value and only failed measurements fail.
fn verdict(rows: &[Row], reference_path: &Path, record_values: bool) -> Result<(), String> {
    let errors: Vec<String> = rows.iter().filter_map(|r| r.value.as_ref().err().map(|e| format!("{}.{}: {e}", r.case, r.quantity))).collect();
    if record_values {
        let values: BTreeMap<(String, String), f64> = rows.iter().filter_map(|r| r.value.as_ref().ok().map(|v| ((r.case.clone(), r.quantity.clone()), *v))).collect();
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

#[test]
#[ignore = "release integration test: about 3 hours on an RTX 4090; see benchmarks/regression/run.sh"]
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
            numerical_relativity_gpu::gpu_available(),
            "the release integration test runs its cases on the GPU, and no GPU device can be opened here (build with the backend of this machine; run it on the RTX 4090)"
        );
    }
    let stamp = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let out_dir = std::env::var_os("NR_REGRESSION_OUT").map(|p| base.join(p)).unwrap_or_else(|| base.join(format!("target/release-regression/{stamp}")));
    let record_values = std::env::var("NR_REGRESSION_RECORD").is_ok_and(|v| v == "1");
    println!("release integration test: cases {}; {}", cases.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "), if outputs.is_empty() { format!("outputs into {}", out_dir.display()) } else { "measuring existing outputs".into() });
    let rows = evaluate(&cases, &base, &out_dir, &outputs, &mut |l| println!("{l}"));
    println!("\n{}", table(&rows));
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
    let run = "format = 2\n[grid]\nspacing = 0.4\npoints = 17\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.05, 0.05, 0.05]\n[evolution]\nt_end = 1.6\n\
        [[observe]]\nkind = \"horizon\"\nevery = 0.4\npuncture = 1\nlevel = 2\nr0 = 0.55\nl_max = 2\n[[observe]]\nkind = \"track\"\nevery = 0.2\n[[observe]]\nkind = \"waves\"\nevery = 0.1\nradii = [1.5, 1.8]\nl_max = 2\n";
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
    assert!(v("first") >= 0.0 && v("first") < 1.6 && (v("first") / 0.4 - (v("first") / 0.4).round()).abs() < 1e-9);
    assert!((v("end") - 1.6).abs() < 1e-9);
    assert!(v("m_mean") > 0.5 && v("m_mean") < 1.5 && v("m_last") > 0.5);
    // the waves measures are `roemer waves`: the same numbers as the library function on the same file
    let o = RunOutput::read(&dir.join("out1/tiny/tiny.h5")).unwrap();
    let a = numerical_relativity::analysis::waveforms::analyse(o.series("waves").unwrap(), 1.0, 1, None).unwrap();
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
    assert!((measure(&o, &q).unwrap() - 5.3).abs() < 1e-12);
    // a maximum at the end of the series is refused
    let mut o2 = RunOutput::new();
    o2.declare("waves", &["t", "re", "im"]);
    for t in [0.0, 1.0, 2.0] {
        o2.push("waves", &[t, t, 0.0]);
    }
    assert!(measure(&o2, &q).is_err());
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
        let rf = numerical_relativity::run::runfile::parse(&text).unwrap();
        assert_eq!(c.gpu, rf.evolution.device == "gpu", "{}", c.name);
        for q in &c.quantities {
            assert!(q.tolerance > 0.0, "{}.{}", c.name, q.name);
            assert!(
                ["mean_after", "first_finite", "last_finite", "value_at", "end_time", "peak_time", "waves_extrapolated_energy", "waves_extrapolated_jz"].contains(&q.measure.as_str()),
                "{}.{}: measure {}",
                c.name,
                q.name,
                q.measure
            );
        }
    }
}
