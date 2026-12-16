//! `numerical_relativity._core`: the compiled part of the Python interface (roadmap 7i, layer 1).
//!
//! The Python package `numerical_relativity` (python/python/numerical_relativity/) wraps these functions in a
//! documented, Pythonic API: `check`, `run`, `load`, `waves`, `version`, `extensions`. This module keeps to plain
//! values (strings, dicts, NumPy arrays); the pure-Rust parts ([`check_text`], [`resolve_device`],
//! [`device_note`]) are tested with `cargo test -p numerical-relativity-python`.
use numerical_relativity::output::RunOutput;
use numerical_relativity::runfile::{RunFile, is_format_2, parse};
use numerical_relativity::runner::{build, describe, validate};
use numerical_relativity::waveforms::analyse;
use numpy::{Complex64, PyArray1};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use std::path::PathBuf;

/// What `roemer check` reports for one run file's text: the description, or the parser's or the checks' message.
pub fn check_text(text: &str, name: &str) -> Result<String, String> {
    if is_format_2(text) {
        let rf = parse(text)?;
        let d = describe(&rf);
        validate(&rf).and_then(|_| build(&rf).map(|_| ()))?;
        return Ok(format!("format 2: {d}"));
    }
    let extensions = roemer::cli::builtin_extensions();
    match extensions.iter().find(|p| p.claims(text)) {
        Some(p) => p.check(name, text).map(|d| format!("{}: {d}", p.name())),
        None => Err(not_format_2(extensions.is_empty())),
    }
}

fn not_format_2(no_extensions: bool) -> String {
    format!(
        "not a format-2 run file (`format = 2`), and no extension reads it{}",
        if no_extensions { ". Run files of the spacetime-pumping study (format 1) need roemer built with the `pump` feature" } else { "" }
    )
}

/// The device a run uses: `requested` (None: the run file's `[evolution] device`), with "gpu" from the file
/// falling back to "cpu" when no GPU is present (the results are the same bit for bit; only the time differs).
/// An explicit `requested = "gpu"` without a GPU is an error.
pub fn resolve_device(file: &str, requested: Option<&str>, gpu_present: impl FnOnce() -> bool) -> Result<String, String> {
    match requested {
        None if file == "gpu" => Ok(if gpu_present() { "gpu" } else { "cpu" }.to_string()),
        None => Ok(file.to_string()),
        Some("cpu") => Ok("cpu".to_string()),
        Some("gpu") if gpu_present() => Ok("gpu".to_string()),
        Some("gpu") => Err("device=\"gpu\": no GPU (CUDA or HIP) device can be opened on this machine".to_string()),
        Some(d) => Err(format!("device must be None, \"cpu\" or \"gpu\", not {d:?}")),
    }
}

/// The progress line announcing a device that differs from the run file's.
pub fn device_note(name: &str, file: &str, used: &str) -> Option<String> {
    (file != used).then(|| {
        if file == "gpu" {
            format!("{name}: the run file asks for the GPU, but none is present: running on the processor (same results, slower)")
        } else {
            format!("{name}: running on the {} (the run file says {file})", if used == "gpu" { "GPU" } else { "processor" })
        }
    })
}

/// The software's version (the workspace's crate version).
#[pyfunction]
fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

/// The git commit the module was built from ("unknown" outside a git checkout).
#[pyfunction]
fn git_commit() -> &'static str {
    roemer::cli::GIT_COMMIT
}

/// The extensions built in: a list of (name, description).
#[pyfunction]
fn extensions() -> Vec<(String, String)> {
    roemer::cli::builtin_extensions().iter().map(|p| (p.name().to_string(), p.about().to_string())).collect()
}

/// True when a GPU (CUDA, or HIP in a HIP build) can be opened.
#[pyfunction]
fn gpu_available() -> bool {
    gpu_present()
}

/// Whether a GPU can be opened, without printing the CUDA loader's panic message when the driver is missing.
fn gpu_present() -> bool {
    // Without the NVIDIA driver the CUDA loader panics (caught inside); that is the expected answer "no", so its
    // message is not printed. The panic hook is process-wide: it is swapped only for the duration of this check.
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let ok = numerical_relativity_gpu::gpu_available();
    std::panic::set_hook(hook);
    ok
}

/// Check a run file's text; `name` is used in extension messages. Raises ValueError with the message.
#[pyfunction]
fn check(text: &str, name: &str) -> PyResult<String> {
    check_text(text, name).map_err(PyValueError::new_err)
}

/// Marks the unwinding that stops a run when the progress callback raised (KeyboardInterrupt included).
struct Stop;

/// Run a format-2 run file's `text` as `name`, writing `out/<name>.h5`; `progress(line)` is called with every
/// progress line (with the GIL held; the run itself releases it). Returns the output's path.
#[pyfunction]
#[pyo3(signature = (text, name, out, device, progress))]
fn run(py: Python<'_>, text: String, name: String, out: PathBuf, device: Option<String>, progress: Py<PyAny>) -> PyResult<PathBuf> {
    if !is_format_2(&text) {
        return Err(PyValueError::new_err(format!(
            "{name}: {}; run files of extensions are run with the roemer program",
            if roemer::cli::builtin_extensions().iter().any(|p| p.claims(&text)) { "an extension's run file, not format 2".to_string() } else { not_format_2(true) }
        )));
    }
    let mut rf: RunFile = parse(&text).and_then(|rf| validate(&rf).map(|_| rf)).map_err(|e| PyValueError::new_err(format!("{name}: {e}")))?;
    let used = resolve_device(&rf.evolution.device, device.as_deref(), gpu_present).map_err(PyValueError::new_err)?;
    let note = device_note(&name, &rf.evolution.device, &used);
    // the checkpoint identity holds no device (runner::checkpoint_identities), so a run resumes on whichever it gets
    rf.evolution.device = used;
    let mut failure: Option<PyErr> = None;
    let mut log = |line: &str| {
        let r = Python::attach(|py| py.check_signals().and_then(|_| progress.call1(py, (line,)).map(|_| ())));
        if let Err(e) = r {
            failure = Some(e);
            std::panic::resume_unwind(Box::new(Stop));
        }
    };
    let result = py.detach(|| {
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            if let Some(n) = &note {
                log(n);
            }
            roemer::cli::run_format_2(&rf, &text, &name, &out, &mut log)
        }))
    });
    match result {
        Ok(Ok(())) => Ok(out.join(format!("{name}.h5"))),
        Ok(Err(e)) => Err(PyRuntimeError::new_err(format!("{name}: {e}"))),
        Err(p) if p.is::<Stop>() => Err(failure.take().unwrap_or_else(|| PyRuntimeError::new_err("run stopped"))),
        Err(p) => {
            let msg = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
            Err(PyRuntimeError::new_err(format!("{name}: panic: {msg}")))
        }
    }
}

/// Read a run's HDF5 output: (attrs: dict str → str, series: dict name → dict column → float64 array), the
/// columns in the file's order.
#[pyfunction]
fn load<'py>(py: Python<'py>, path: PathBuf) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PyDict>)> {
    let o = py.detach(|| RunOutput::read(&path)).map_err(PyValueError::new_err)?;
    let attrs = PyDict::new(py);
    for (k, v) in o.attrs() {
        attrs.set_item(k, v)?;
    }
    let series = PyDict::new(py);
    for (name, s) in o.all_series() {
        let cols = PyDict::new(py);
        for (c, col) in s.columns.iter().enumerate() {
            let data: Vec<f64> = s.rows.iter().map(|r| r[c]).collect();
            cols.set_item(col, PyArray1::from_vec(py, data))?;
        }
        series.set_item(name, cols)?;
    }
    Ok((attrs, series))
}

fn complex<'py>(py: Python<'py>, v: &[[f64; 2]]) -> Bound<'py, PyArray1<Complex64>> {
    PyArray1::from_vec(py, v.iter().map(|c| Complex64::new(c[0], c[1])).collect())
}

/// Analyse the `series` (a `waves` observer) of a run's output: a dict with radii, l_max, omega0, dt, resampled,
/// e_rad and j_z per radius (arrays), and, when there are more radii than `order`, order, e_rad_inf, j_z_inf, u
/// and psi4 / strain (dicts (l, m) → complex array of R ψ_lm, R h_lm at infinity).
#[pyfunction]
#[pyo3(signature = (path, mass, order, series, omega0))]
fn waves<'py>(py: Python<'py>, path: PathBuf, mass: f64, order: usize, series: String, omega0: Option<f64>) -> PyResult<Bound<'py, PyDict>> {
    let w = py
        .detach(|| -> Result<_, String> {
            let o = RunOutput::read(&path)?;
            let s = o.series(&series).ok_or(format!("{}: no series '{series}'", path.display()))?;
            analyse(s, mass, order, omega0).map_err(|e| format!("{}: {e}", path.display()))
        })
        .map_err(PyValueError::new_err)?;
    let d = PyDict::new(py);
    d.set_item("radii", PyArray1::from_slice(py, &w.radii))?;
    d.set_item("l_max", w.l_max)?;
    d.set_item("modes", PyList::new(py, w.modes.iter().map(|&(l, m)| PyTuple::new(py, [l, m]).unwrap()))?)?;
    d.set_item("omega0", w.omega0)?;
    d.set_item("dt", w.dt)?;
    d.set_item("resampled", w.resampled)?;
    d.set_item("e_rad", PyArray1::from_slice(py, &w.e_rad))?;
    d.set_item("j_z", PyArray1::from_slice(py, &w.j_z))?;
    if let Some(x) = &w.extrapolated {
        d.set_item("order", x.order)?;
        d.set_item("e_rad_inf", x.e_rad)?;
        d.set_item("j_z_inf", x.j_z)?;
        d.set_item("u", PyArray1::from_slice(py, &x.u))?;
        let (psi4, strain) = (PyDict::new(py), PyDict::new(py));
        for (k, &(l, m)) in w.modes.iter().enumerate() {
            psi4.set_item((l, m), complex(py, &x.psi4[k]))?;
            strain.set_item((l, m), complex(py, &x.strain[k]))?;
        }
        d.set_item("psi4", psi4)?;
        d.set_item("strain", strain)?;
    }
    Ok(d)
}

/// The module `numerical_relativity._core`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(git_commit, m)?)?;
    m.add_function(wrap_pyfunction!(extensions, m)?)?;
    m.add_function(wrap_pyfunction!(gpu_available, m)?)?;
    m.add_function(wrap_pyfunction!(check, m)?)?;
    m.add_function(wrap_pyfunction!(run, m)?)?;
    m.add_function(wrap_pyfunction!(load, m)?)?;
    m.add_function(wrap_pyfunction!(waves, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const STAR: &str = "format = 2\n[grid]\nspacing = 1.0\npoints = 21\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n";

    /// A good run file is described; a bad one gives the parser's message; other text is refused.
    #[test]
    fn checks_run_files() {
        let d = check_text(STAR, "star").unwrap();
        assert!(d.starts_with("format 2: 1 level(s) of 21³"), "{d}");
        let e = check_text(&STAR.replace("points = 21", "points = \"many\""), "star").unwrap_err();
        assert!(e.contains("points"), "{e}");
        assert!(check_text("hello", "x").unwrap_err().contains("not a format-2 run file"));
    }

    /// The device: the file's unless requested; a GPU file without a GPU falls back to the processor.
    #[test]
    fn devices() {
        assert_eq!(resolve_device("cpu", None, || false).unwrap(), "cpu");
        assert_eq!(resolve_device("gpu", None, || true).unwrap(), "gpu");
        assert_eq!(resolve_device("gpu", None, || false).unwrap(), "cpu");
        assert_eq!(resolve_device("gpu", Some("cpu"), || true).unwrap(), "cpu");
        assert_eq!(resolve_device("cpu", Some("gpu"), || true).unwrap(), "gpu");
        assert!(resolve_device("cpu", Some("gpu"), || false).is_err());
        assert!(resolve_device("cpu", Some("tpu"), || true).is_err());
        assert!(device_note("s", "cpu", "cpu").is_none());
        assert!(device_note("s", "gpu", "cpu").unwrap().contains("none is present"));
    }
}
