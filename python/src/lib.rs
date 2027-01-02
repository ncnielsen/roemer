//! `roemer._core`: the compiled part of the Python interface.
//!
//! The Python package `roemer` (python/python/roemer/) wraps these functions in a
//! documented, Pythonic API: `check`, `run`, `load`, `waves`, `version`, `extensions` and typed exceptions. This
//! module keeps to plain values (strings, dicts, NumPy arrays). Its errors are one exception, `_core.CoreError`, with
//! the arguments `(kind, message)`; the package raises the exception class of `kind` (`"run_file"`: RunFileError,
//! `"initial_data"`: InitialDataError, …): the kind of the core's [`Error`] variant ([`kind_of`]). The pure-Rust parts
//! ([`check_info`], [`kind_of`], [`resolve_device`], [`device_note`]) are tested with
//! `cargo test -p roemer-python`.
//!
//! Run files are read with the registry of the built-in pieces and the built-in extensions'
//! ([`registry`]), as `roemer` reads them: boson and Proca stars, FUKA data, tabulated equations of state and
//! `[neutrinos]` parse from Python as from the program.
use roemer_core::Error;
use roemer_core::run::finished::{self, Before};
use roemer_core::run::output::RunOutput;
use roemer_core::run::registry::Registry;
use roemer_core::run::runfile::{DeviceKind, RunFile, is_run_file, notes, parse_in, FORMAT};
use roemer_core::analysis::waveforms::analyse;
use numpy::{Complex64, PyArray1};
use pyo3::create_exception;
use pyo3::exceptions::PyException;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

create_exception!(_core, CoreError, PyException, "An error of the compiled core: args (kind, message).");

/// An error with its kind: "run_file", "device", "initial_data", "checkpoint", "run", "output", "waveform" or
/// "extensions" (the package maps each to an exception class).
pub type Failure = (&'static str, String);

fn core_err((kind, msg): Failure) -> PyErr {
    CoreError::new_err((kind, msg))
}

/// The kind (the package's exception class) of each variant of the core's [`Error`]: a run file (or its equation of
/// state) "run_file", initial data "initial_data", a checkpoint "checkpoint", the GPU "device", a run's output
/// "output", a waveform "waveform", an extension "extensions"; a run that failed while evolving and everything else
/// "run".
pub fn kind_of(e: &Error) -> &'static str {
    match e {
        Error::RunFile { .. } | Error::Eos { .. } => "run_file",
        Error::InitialData { .. } => "initial_data",
        Error::Checkpoint { .. } => "checkpoint",
        Error::Device { .. } => "device",
        Error::Output { .. } => "output",
        Error::Waveform { .. } => "waveform",
        Error::Extension { .. } => "extensions",
        _ => "run",
    }
}

/// The core's error with its kind ([`kind_of`]).
pub fn with_kind(e: Error) -> Failure {
    (kind_of(&e), e.to_string())
}

/// The pieces of run files: the built-in ones and those of the extensions built in (made once).
pub fn registry() -> Result<Arc<Registry>, Error> {
    static R: OnceLock<Result<Arc<Registry>, Error>> = OnceLock::new();
    R.get_or_init(|| Registry::with(&roemer::cli::builtin_extensions()).map(Arc::new)).clone()
}

/// The `[grid]` of a run file, as `check` reports it.
#[derive(Debug, Clone, PartialEq)]
pub struct GridInfo {
    pub levels: usize,
    pub points: usize,
    pub spacing: f64,
    /// The finest level's spacing: `spacing / 2^(levels − 1)`.
    pub finest_spacing: f64,
    pub centre: [f64; 3],
    pub periodic: bool,
    pub follow: bool,
    pub adaptive: bool,
    /// The first level with one box per body; the coarsest is level 1.
    pub chains_first_level: Option<usize>,
}

/// What `check` finds in a run file.
#[derive(Debug, Clone, PartialEq)]
pub struct CheckInfo {
    /// "format 4", or the name of the extension that reads the file.
    pub format: String,
    /// The initial data's `kind` (not of an extension's file).
    pub kind: Option<String>,
    /// The description `roemer check` prints (after "NAME: format 4: ").
    pub description: String,
    pub grid: Option<GridInfo>,
    /// The processor memory the run needs, in GB (not of an extension's file).
    pub memory_gb: Option<f64>,
    /// The memory this machine has available, in GB (Linux).
    pub available_gb: Option<f64>,
    /// The run file's `[device] kind`.
    pub device: Option<String>,
    pub observers: Vec<String>,
    /// The extensions' tables the file has (`[neutrinos]`, …).
    pub sections: Vec<String>,
    pub warnings: Vec<String>,
    /// Options with a value that was measured to be better for this kind of run ([`RunFile::suggestions`]), one sentence or more each.
    pub suggestions: Vec<String>,
    /// The numerical options that the run can use, its file does not set and for which there is no suggestion ([`RunFile::options_without_advice`]).
    pub without_advice: Vec<String>,
    /// Which defaults and repaired faults are newer than the file's `defaults`, and which of its files are not here.
    pub notes: Vec<String>,
    /// Whether the boxes' layout was checked (not when the run needs more memory than the machine has).
    pub layout_checked: bool,
    /// Whether the initial data were set up (`data = True`).
    pub data_checked: bool,
}

/// The memory this machine has available, in GB (Linux: `MemAvailable` of /proc/meminfo; None elsewhere).
fn available_memory_gb() -> Option<f64> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|l| l.starts_with("MemAvailable:"))?;
    let kb: f64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024.0 / 1e9)
}

fn initial_data_kind(text: &str) -> Option<String> {
    let t: toml::Table = text.parse().ok()?;
    t.get("initial_data")?.as_table()?.get("kind")?.as_str().map(str::to_string)
}

/// What `roemer check` reports for one run file's text, as a structure (the file's paths count from `folder`): parsed with [`registry`], described, the
/// layout checked (when the memory fits `available`) and, with `data`, the initial data set up. `why_no_gpu` is
/// asked only for a file that says `[device] kind = "gpu"`.
pub fn check_info(text: &str, name: &str, folder: &Path, data: bool, available: Option<f64>, why_no_gpu: impl FnOnce() -> Option<String>) -> Result<CheckInfo, Failure> {
    let reg = registry().map_err(with_kind)?;
    if is_run_file(text) {
        let rf = parse_in(text, folder, &reg).map_err(with_kind)?;
        let need = reg.memory_estimate_gb(&rf);
        let fits = available.is_none_or(|a| need <= a);
        let mut warnings: Vec<String> = rf.warnings().iter().map(|w| w.trim_start_matches("warning: ").to_string()).collect();
        if let (false, Some(a)) = (fits, available) {
            warnings.push(format!("the run needs about {need:.1} GB, this machine has {a:.1} GB available: checked without laying out its boxes{}", if data { " (and without its initial data)" } else { "" }));
        }
        if let Some(why) = rf.device.is_gpu().then(why_no_gpu).flatten() {
            warnings.push(format!("[device] kind = \"gpu\": no usable graphics card here ({why}); nr.run runs it on the processor (same results, slower), roemer run stops"));
        }
        match (fits, data) {
            (false, _) => reg.validate(&rf).map_err(with_kind)?,
            (true, false) => reg.check_layout(&rf).map_err(with_kind)?,
            (true, true) => {
                reg.check_layout(&rf).map_err(with_kind)?;
                reg.build(&rf).map(|_| ()).map_err(with_kind)?
            }
        }
        let g = &rf.grid;
        return Ok(CheckInfo {
            format: format!("format {FORMAT}"),
            kind: initial_data_kind(text),
            description: reg.describe(&rf),
            grid: Some(GridInfo {
                levels: g.levels,
                points: g.points,
                spacing: g.spacing,
                finest_spacing: g.spacing / 2f64.powi(g.levels.saturating_sub(1) as i32),
                centre: g.centre,
                periodic: g.periodic,
                follow: g.follow.is_some(),
                adaptive: g.adaptive.is_some(),
                chains_first_level: g.chains_from.map(|l| l + 1),
            }),
            memory_gb: Some(need),
            available_gb: available,
            device: Some(rf.device.kind.to_string()),
            observers: rf.observe.iter().map(|o| o.kind.clone()).collect(),
            sections: rf.sections.keys().cloned().collect(),
            warnings,
            suggestions: rf.suggestions().iter().map(|s| s.to_string()).collect(),
            without_advice: rf.options_without_advice(),
            notes: notes(text, folder, &reg),
            layout_checked: fits,
            data_checked: fits && data,
        });
    }
    let extensions = roemer::cli::builtin_extensions();
    match roemer_core::run::extension::claimant(&extensions, text).map_err(|e| with_kind(e.or_kind(Error::run_file)))? {
        Some(p) => {
            let d = p.check(name, text).map_err(|e| with_kind(e.or_kind(Error::run_file)))?;
            Ok(CheckInfo {
                format: p.name().to_string(),
                kind: None,
                description: d,
                grid: None,
                memory_gb: None,
                available_gb: available,
                device: None,
                observers: Vec::new(),
                sections: Vec::new(),
                warnings: Vec::new(),
                suggestions: Vec::new(),
                without_advice: Vec::new(),
                notes: Vec::new(),
                layout_checked: false,
                data_checked: false,
            })
        }
        None => Err(("run_file", roemer::cli::not_a_run_file(text))),
    }
}

/// The text `roemer check` prints for the file: "format 4: …" or "EXTENSION: …".
pub fn check_text(text: &str, name: &str) -> Result<String, String> {
    check_info(text, name, Path::new(""), false, available_memory_gb(), roemer::cli::why_no_gpu).map(|c| format!("{}: {}", c.format, c.description)).map_err(|(_, e)| e)
}

/// The device a run uses: `requested` (None: the run file's `[device] kind`), with "gpu" from the file
/// falling back to "cpu" when no GPU is present (the results are computationally equivalent, identical to the last bit;
/// only the time differs). An explicit `requested = "gpu"` without a GPU is an error.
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
    roemer::cli::gpu_usable()
}

/// Check a run file's text (`name` is used in extension messages; `folder`: where its paths count from): a dict of [`CheckInfo`]'s fields, `grid` a dict
/// or None. Raises CoreError(kind, message).
#[pyfunction]
#[pyo3(signature = (text, name, folder, data))]
fn check<'py>(py: Python<'py>, text: String, name: String, folder: PathBuf, data: bool) -> PyResult<Bound<'py, PyDict>> {
    let c = py.detach(|| check_info(&text, &name, &folder, data, available_memory_gb(), roemer::cli::why_no_gpu)).map_err(core_err)?;
    let d = PyDict::new(py);
    d.set_item("format", &c.format)?;
    d.set_item("kind", &c.kind)?;
    d.set_item("description", &c.description)?;
    match &c.grid {
        Some(g) => {
            let gd = PyDict::new(py);
            gd.set_item("levels", g.levels)?;
            gd.set_item("points", g.points)?;
            gd.set_item("spacing", g.spacing)?;
            gd.set_item("finest_spacing", g.finest_spacing)?;
            gd.set_item("centre", PyTuple::new(py, g.centre)?)?;
            gd.set_item("periodic", g.periodic)?;
            gd.set_item("follow", g.follow)?;
            gd.set_item("adaptive", g.adaptive)?;
            gd.set_item("chains_first_level", g.chains_first_level)?;
            d.set_item("grid", gd)?;
        }
        None => d.set_item("grid", py.None())?,
    }
    d.set_item("memory_gb", c.memory_gb)?;
    d.set_item("available_gb", c.available_gb)?;
    d.set_item("device", &c.device)?;
    d.set_item("observers", &c.observers)?;
    d.set_item("sections", &c.sections)?;
    d.set_item("warnings", &c.warnings)?;
    d.set_item("suggestions", &c.suggestions)?;
    d.set_item("without_advice", &c.without_advice)?;
    d.set_item("notes", &c.notes)?;
    d.set_item("layout_checked", c.layout_checked)?;
    d.set_item("data_checked", c.data_checked)?;
    Ok(d)
}

/// Marks the unwinding that stops a run when the progress callback raised (KeyboardInterrupt included).
struct Stop;

/// Read and check a run file's text for `run` (its paths count from `folder`): parsed with [`registry`] and validated.
pub fn run_file_of(text: &str, name: &str, folder: &Path) -> Result<(RunFile, Arc<Registry>), Failure> {
    let reg = registry().map_err(with_kind)?;
    if !is_run_file(text) {
        let ext = roemer::cli::builtin_extensions();
        return Err((
            "run_file",
            format!(
                "{name}: {}; run files of extensions are run with the roemer program",
                if ext.iter().any(|p| p.claims(text)) { "an extension's run file".to_string() } else { roemer::cli::not_a_run_file(text) }
            ),
        ));
    }
    let rf = parse_in(text, folder, &reg).and_then(|rf| reg.validate(&rf).map(|_| rf)).map_err(|e| with_kind(e.prefixed(name)))?;
    Ok((rf, reg))
}

/// Why the run `name` of a run file given as text may not write into `out`: the completed result there is another run's, or does not say
/// whose it is. (A loop over texts without names would keep its last result only.)
fn of_another_run(rf: &RunFile, name: &str, out: &Path) -> Result<(), Failure> {
    if !finished::completed(out, name) {
        return Ok(());
    }
    let whose = match finished::before(out, name, &rf.identity, &rf.inputs, env!("CARGO_PKG_VERSION")).map_err(with_kind)? {
        Before::Replaces(_) => "holds the completed result of another run, with other settings or input files",
        Before::Unknown(_) => "holds a completed result that does not say its settings, so that it may be another run's",
        _ => return Ok(()),
    };
    let path = out.join(format!("{name}.h5"));
    Err(("output", format!("nothing run: {} {whose}; give each run a name of its own with name=..., or another folder with out=..., or remove that file", path.display())))
}

/// Run a run file's `text` as `name` (its paths count from `folder`), writing `out/<name>.h5`; `progress(line)` is called with every
/// progress line (with the GIL held; the run itself releases it). `given_as_text`: refuse to replace another run's completed result
/// ([`of_another_run`]). Returns the output's path.
#[pyfunction]
#[pyo3(signature = (text, name, folder, out, device, progress, given_as_text))]
#[allow(clippy::too_many_arguments)]
fn run(py: Python<'_>, text: String, name: String, folder: PathBuf, out: PathBuf, device: Option<String>, progress: Py<PyAny>, given_as_text: bool) -> PyResult<PathBuf> {
    let (mut rf, reg) = run_file_of(&text, &name, &folder).map_err(core_err)?;
    let used = resolve_device(rf.device.kind.name(), device.as_deref(), gpu_present).map_err(|e| core_err(("device", e)))?;
    if given_as_text {
        of_another_run(&rf, &name, &out).map_err(core_err)?;
    }
    let mut first: Vec<String> = notes(&text, &folder, &reg).into_iter().map(|n| format!("{name}: note: {n}")).collect();
    first.extend(device_note(&name, rf.device.kind.name(), &used));
    // the checkpoint identity holds no device ([`roemer_core::run::runfile::RunFile::identity`]), so a run resumes on whichever it gets
    rf.device.kind = if used == "gpu" { DeviceKind::Gpu } else { DeviceKind::Cpu };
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
            for l in &first {
                log(l);
            }
            roemer::cli::run_file_with(&rf, &text, &name, &out, None, Some(reg), &mut log)
        }))
    });
    match result {
        Ok(Ok(())) => Ok(out.join(format!("{name}.h5"))),
        Ok(Err(e)) => Err(core_err(with_kind(e.prefixed(&name)))),
        Err(p) if p.is::<Stop>() => Err(failure.take().unwrap_or_else(|| core_err(("run", "run stopped".into())))),
        Err(p) => {
            let msg = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
            Err(core_err(("run", format!("{name}: panic: {msg}"))))
        }
    }
}

/// Read a run's HDF5 output: (attrs: dict str → str, series: dict name → dict column → float64 array), the
/// columns in the file's order.
#[pyfunction]
fn load<'py>(py: Python<'py>, path: PathBuf) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PyDict>)> {
    let o = py.detach(|| RunOutput::read(&path)).map_err(|e| core_err(with_kind(e)))?;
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
/// e_rad and j_z per radius (arrays), vectors (the angular vectors of the record), e_rad_formula and j_z_formula (at
/// infinity from each radius, order 2), notes, and, when there are more radii than `order`, order, e_rad_inf, j_z_inf, u
/// and psi4 / strain (dicts (l, m) → complex array of R ψ_lm, R h_lm at infinity).
#[pyfunction]
#[pyo3(signature = (path, mass, order, series, omega0))]
fn waves<'py>(py: Python<'py>, path: PathBuf, mass: f64, order: usize, series: String, omega0: Option<f64>) -> PyResult<Bound<'py, PyDict>> {
    let w = py
        .detach(|| -> Result<_, Failure> {
            let o = RunOutput::read(&path).map_err(with_kind)?;
            let s = o.series(&series).ok_or(("output", format!("{}: no series '{series}'", path.display())))?;
            let vectors = roemer_core::analysis::psi4::Psi4Vectors::of(&o).map_err(|e| ("output", format!("{}: {e}", path.display())))?;
            analyse(s, vectors, mass, order, omega0).map_err(|e| with_kind(e.prefixed(path.display())))
        })
        .map_err(core_err)?;
    let d = PyDict::new(py);
    d.set_item("radii", PyArray1::from_slice(py, &w.radii))?;
    d.set_item("l_max", w.l_max)?;
    d.set_item("modes", PyList::new(py, w.modes.iter().map(|&(l, m)| PyTuple::new(py, [l, m]).unwrap()))?)?;
    d.set_item("omega0", w.omega0)?;
    d.set_item("dt", w.dt)?;
    d.set_item("resampled", w.resampled)?;
    d.set_item("notes", &w.notes)?;
    d.set_item("e_rad", PyArray1::from_slice(py, &w.e_rad))?;
    d.set_item("j_z", PyArray1::from_slice(py, &w.j_z))?;
    d.set_item("vectors", w.vectors.to_string())?;
    d.set_item("e_rad_formula", PyArray1::from_slice(py, &w.one_sphere.e_rad[1]))?;
    d.set_item("j_z_formula", PyArray1::from_slice(py, &w.one_sphere.j_z[1]))?;
    d.set_item("notes", &w.notes)?;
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

/// The module `roemer._core`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("CoreError", m.py().get_type::<CoreError>())?;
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

    const STAR: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 21\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n";

    /// A good run file is described; a bad one gives the parser's message; other text is refused.
    #[test]
    fn checks_run_files() {
        let d = check_text(STAR, "star").unwrap();
        assert!(d.starts_with("format 4: 1 level(s) of 21³"), "{d}");
        let e = check_text(&STAR.replace("points = 21", "points = \"many\""), "star").unwrap_err();
        assert!(e.contains("points"), "{e}");
        assert!(check_text("hello", "x").unwrap_err().contains("format"));
    }

    /// The structured check: kind, grid, memory, observers; a memory larger than the machine's is a warning, a GPU
    /// file without a GPU too.
    #[test]
    fn check_info_fields() {
        let c = check_info(STAR, "star", Path::new(""), false, Some(1e6), || None).unwrap();
        assert_eq!((c.format.as_str(), c.kind.as_deref(), c.device.as_deref()), ("format 4", Some("tov"), Some("cpu")));
        let g = c.grid.unwrap();
        assert_eq!((g.levels, g.points, g.spacing, g.finest_spacing), (1, 21, 1.0, 1.0));
        assert_eq!(c.observers, ["fluid"]);
        assert!(c.memory_gb.unwrap() > 0.0 && c.warnings.is_empty() && c.layout_checked && !c.data_checked);
        assert!(c.suggestions.is_empty() && c.without_advice.iter().any(|o| o == "[evolution] dissipation_weight"), "{:?}", c.without_advice);
        let c = check_info(&STAR.replace("[evolution]\n", "[device]\nkind = \"gpu\"\n[evolution]\n"), "star", Path::new(""), false, Some(1e-9), || Some("no driver".into())).unwrap();
        assert_eq!(c.warnings.len(), 2, "{:?}", c.warnings);
        assert!(c.warnings.iter().any(|w| w.contains("no usable graphics card here (no driver)")), "{:?}", c.warnings);
        assert!(!c.layout_checked);
        assert_eq!(check_info("hello", "x", Path::new(""), false, None, || None).unwrap_err().0, "run_file");
    }

    /// The kinds of the core's errors: one per variant, whatever the message says.
    #[test]
    fn error_kinds() {
        assert_eq!(kind_of(&Error::checkpoint("results/checkpoints/a.ckpt: written by a different run file; remove it")), "checkpoint");
        assert_eq!(kind_of(&Error::initial_data("[initial_data] boson_star: the shooting did not converge")), "initial_data");
        assert_eq!(kind_of(&Error::device("[device] kind = \"gpu\": no usable graphics card found")), "device");
        assert_eq!(kind_of(&Error::run_file("[grid] points: must be a whole number")), "run_file");
        assert_eq!(kind_of(&Error::numerics("non-finite state at t = 3")), "run");
        assert_eq!(kind_of(&Error::in_box(1, 0, "con2prim failed")), "run");
        assert_eq!(kind_of(&Error::other("a checkpoint mentioned in passing")), "run");
        assert_eq!(kind_of(&Error::output("a.h5: not HDF5")), "output");
        // the message's prefix keeps the kind
        assert_eq!(with_kind(Error::checkpoint("x.ckpt: damaged").prefixed("star")), ("checkpoint", "star: x.ckpt: damaged".to_string()));
    }

    /// The kinds the core gives a failed run: a damaged checkpoint, missing FUKA data, a missing GPU stepper.
    #[test]
    fn run_failures_have_their_kinds() {
        let dir = std::env::temp_dir().join(format!("nr_python_kinds_{}", std::process::id()));
        let ck = dir.join("checkpoints");
        std::fs::create_dir_all(&ck).unwrap();
        std::fs::write(ck.join("star.ckpt"), b"not a checkpoint").unwrap();
        let rf = roemer_core::run::runfile::parse(STAR).unwrap();
        let e = roemer_core::run::runner::run(&rf, "star", &dir, &[], |_| {}).unwrap_err();
        assert_eq!(kind_of(&e), "checkpoint", "{e}");
        let gpu = roemer_core::run::runfile::parse(&STAR.replace("[evolution]\n", "[device]\nkind = \"gpu\"\n[evolution]\n")).unwrap();
        let e = roemer_core::run::runner::run(&gpu, "gpu_star", &dir, &[], |_| {}).unwrap_err();
        assert_eq!(kind_of(&e), "device", "{e}");
        std::fs::remove_dir_all(&dir).ok();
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
