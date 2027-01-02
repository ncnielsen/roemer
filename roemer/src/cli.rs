//! `roemer`: run, check and convert numerical-relativity run files.
//!
//! ```text
//! roemer run [--out DIR] [--rerun] [--gpus N|all|0,1] [--prepare-ahead auto|always|never] FILE...
//!                                    run each file; resumable:
//!                                    a run whose output DIR/NAME.h5 says it completed, with
//!                                    the same settings and input files, is skipped (--rerun: computed again,
//!                                    its output replaced, a checkpoint it kept removed; a branch, --from, is
//!                                    never skipped); interrupted ones continue
//!                                    from their checkpoint (DIR/checkpoints/); while an extension
//!                                    run evolves on the GPU, the next file's initial data are
//!                                    solved on the processor (auto; always: also beside CPU runs)
//!                                    --gpus: the graphics cards of a run of vacuum, cosmology or stars on refined grids, instead of the file's
//!                                    `[device] gpus`: so many, all, or these by number
//!                                    --computers: another computer whose cards take part, where `roemer assist`
//!                                    listens, instead of the file's `[device] computers`
//! roemer run [--out DIR] --from CHECKPOINT FILE.toml
//!                                    branch: start FILE.toml from another run's checkpoint, at its
//!                                    time, with FILE's numerics (dissipation, courant, t_end, device,
//!                                    [fluid] numerics, gauge parameters, observers); grid and initial
//!                                    data must match (every system but cosmology)
//! roemer check [--data] [--full] [--gpus N] [--measure NUMBERS.toml] FILE...
//!                                    read every file and report the grid, the memory
//!                                    (warns when it exceeds this machine's) and the boxes' layout,
//!                                    without setting up the initial data (--data: those too); says which
//!                                    defaults and repaired faults are newer than the file's `defaults`, and
//!                                    which of its files are not here; --full: only print the file with every
//!                                    default written out; warns
//!                                    when kind = "gpu" finds no usable card here;
//!                                    ends with exit code 1 on any problem. For several cards it times them and prints the numbers
//!                                    the run is planned with, the plan and what limits it; --measure: also write
//!                                    the numbers of this computer's cards (--gpus; default all) to a file for
//!                                    `[device] machine_file`; then FILE may be left out
//! roemer assist --listen ADDRESS:PORT --from ADDRESS [--gpus N|all|0,1] [--again]
//!                                    lend this computer's cards to one vacuum run of the computer with the address
//!                                    given with --from (its run file or --computers names ADDRESS:PORT); --again: then
//!                                    wait for the next run. The connection is neither encrypted nor signed: use a
//!                                    direct cable or a network you trust
//! roemer convert FILE...             write FILE.toml next to each run file an extension converts (no built-in
//!                                    extension does)
//! roemer extensions                  list the extensions built in
//! roemer lorene-points FILE.toml [--out POINTS]
//!                                    for `[initial_data] kind = "lorene"`: write the grid points of the
//!                                    run's boxes, on refined levels also their cell centres (default:
//!                                    the values file's name with .points), for
//!                                    lorene-export to evaluate the LORENE data set at
//! roemer fuka-points FILE.toml [--out POINTS]
//!                                    the same for `[initial_data] kind = "fuka"`: the points at
//!                                    which fuka-export evaluates the FUKA data set (km with the IAU's G M_sun);
//!                                    also for `kind = "fuka_hole"`, with spheres about the horizon added
//! roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv]
//!                                    Ψ₄ modes of a `waves` observer: radiated energy and J_z per radius,
//!                                    at infinity from each sphere (published formula) and by a
//!                                    polynomial in 1/R, the strain; CSV of u, Re/Im of R ψ_lm and R h_lm
//!                                    at infinity by the chosen method
//! roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 24] [--radial 12] [--dt 0.2] [--t-start T] [--t-end T]
//!            [--l-out 8] [--mass M] [--out FILE.h5] [--filter replace|remove] [--l-filter L] [--l-record L]
//!            [--n-phi N]
//!                                    Cauchy-characteristic extraction of a `cce_worldtube` record: the
//!                                    strain, news and Ψ₄ at null infinity per (l, m)
//! roemer cce memory CCE.h5 [--mass M] [--out FILE.h5]
//!                                    the energy-flux memory and the balance-law report of a `roemer cce`
//!                                    output
//! roemer testbed TEST [options]      a standard "Apples with Apples" testbed: TEST is
//!                                    robust-stability, linear-wave, gauge-wave-A or
//!                                    shifted-gauge-wave-A (A = 0.01, 0.1, ...),
//!                                    gowdy-expanding or gowdy-collapsing; options --rho 1,2,4 --t-end 1000
//!                                    --every 10 --ko 0 --kappa1 0 [--divide-by-lapse true]
//!                                    --gauge specified|puncture|puncture-ch [--scheme z4c|ccz4|z4cc|bssn] --out DIR
//! roemer cluster COMMAND ...         runs on several machines (feature `cluster`, on by default):
//!                                    add JOB.toml | status | dispatch | collect | run [SECONDS] | cancel NAME |
//!                                    retry NAME | migrate NAME | verify NAME [MINUTES] [--from-checkpoint] |
//!                                    compare NAME | compare DIR DIR
//! ```
//!
//! An option that a command does not know, or that would have no effect, is refused by name. **Exit codes:** 0 done;
//! 1 refused before anything ran, or a command other than `run` and `testbed` failed; 2 the command line is not
//! understood; 3 a run failed (`run`, `testbed`; the other files were run). Failures are said on stderr.
//!
//! Run files: format 4 (any evolution the software can do, `roemer_core::run::runfile`), one HDF5 output per run. Other run files are read by extensions (`roemer_core::run::extension::Extension`),
//! compiled in: `roemer` itself has none, and any program can call [`main_with`] with its own list.
use roemer_core::Error;
use roemer_core::cce::cli::{arguments, number, Failed};
use roemer_core::run::cards::Cards;
use roemer_core::run::finished::{self, Before};
pub use roemer_core::run::extension::{Extension, Prepared};
pub use roemer_core::run::registry::Registry;
use std::path::{Path, PathBuf};

/// The git commit this binary was built from (build.rs), for the outputs' provenance.
pub const GIT_COMMIT: &str = match option_env!("NR_GIT_COMMIT") {
    Some(c) => c,
    None => "unknown",
};

use std::process::ExitCode;

const NO_FILE: &str = "give a run file";
const ANOTHER_OUT: &str = "give another name with --out";

const USAGE: &str = "usage: roemer run [--out DIR] [--rerun] [--gpus N|all|0,1] [--computers ADDRESS:PORT] [--prepare-ahead auto|always|never] FILE... | roemer run [--out DIR] --from CHECKPOINT FILE.toml | roemer check [--data] [--full] [--gpus N|all|0,1] [--computers ADDRESS:PORT] [--measure NUMBERS.toml] FILE... | roemer assist --listen ADDRESS:PORT --from ADDRESS [--gpus N|all|0,1] [--again] | roemer convert FILE... | roemer extensions | roemer lorene-points FILE.toml [--out POINTS] | roemer fuka-points FILE.toml [--out POINTS] | roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv] | roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 24] [--radial 12] [--dt 0.2] [--t-start T] [--t-end T] [--l-out 8] [--mass M] [--out FILE.h5] [--filter replace|remove] [--l-filter L] [--l-record L] [--n-phi N] | roemer cce memory CCE.h5 [--mass M] [--out FILE.h5] (validated at r = 30 of one binary only) | roemer testbed TEST [--rho 1,2,4] [--t-end 1000] [--every 10] [--ko 0] [--kappa1 0] [--divide-by-lapse false] [--gauge specified|puncture|puncture-ch] [--scheme z4c|ccz4|z4cc|bssn] [--impose-algebraic-constraints false] [--ricci-gamma evolved|from_metric] [--dissipation-weight one|sqrt_chi] [--out DIR] | roemer cluster add|status|dispatch|collect|run|cancel|retry|migrate|verify|compare ... | roemer --help | roemer --version";

/// `usage` with each command on a line of its own.
fn in_lines(usage: &str) -> String {
    usage.replace(" | roemer ", "\n       roemer ")
}

/// What `--help` says of the command `cmd` (of an unknown one: everything).
fn usage_of(cmd: &str) -> String {
    let lines: Vec<&str> = USAGE.trim_start_matches("usage: ").split(" | ").filter(|u| u.split_whitespace().nth(1) == Some(cmd)).collect();
    if lines.is_empty() { USAGE.to_string() } else { format!("usage: {}", lines.join(" | ")) }
}

/// A command line that is not understood: said on stderr, exit code 2.
fn misuse(cmd: &str, why: &str) -> ExitCode {
    eprintln!("roemer {cmd}: {why}\n{}", usage_of(cmd));
    ExitCode::from(2)
}

/// The exit code of a command other than `run` and `testbed`: 0, 1 (its work failed, or it refused) or 2 (its command
/// line is not understood); why, on stderr.
fn ended(cmd: &str, r: Result<(), Failed>) -> ExitCode {
    match r {
        Ok(()) => ExitCode::SUCCESS,
        Err(Failed::Arguments(e)) => misuse(cmd, &e),
        Err(Failed::Work(e)) => {
            eprintln!("roemer {cmd}: {e}");
            ExitCode::FAILURE
        }
    }
}

/// Some run failed (`roemer run`, `roemer testbed`): what was refused before anything ran is exit code 1.
fn a_run_failed() -> ExitCode {
    ExitCode::from(3)
}

mod outputs;

fn name_of(path: &Path) -> String {
    path.file_stem().and_then(|s| s.to_str()).unwrap_or("run").to_string()
}

/// When `roemer run` prepares the next extension run file's initial data while the current file evolves
/// (`--prepare-ahead`).
#[derive(Clone, Copy)]
enum Ahead {
    /// While the current run evolves on the GPU (the extension's `evolves_on_gpu`): the default.
    Auto,
    /// Always, also beside a run on the processor (for tests; results are the same, only the timing differs).
    Always,
    /// Never: one file after another.
    Never,
}

/// An extension's `prepare` on its own thread, in a rayon pool as large as the caller's, so the parallel sums are split
/// as in the run that would otherwise solve the data itself (the same results; with one thread, computationally equivalent, identical to the last bit).
/// A pool that cannot be built means no preparation: the run then solves its data itself.
fn prepare_ahead(p: &dyn Extension, name: &str, text: &str, out: &Path, threads: usize) -> Option<roemer_core::Result<Prepared>> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().ok()?;
    pool.install(|| p.prepare(name, text, out))
}

/// Run one parsed run file as `roemer run` does: `out/<name>.h5` with the provenance attributes (format,
/// version, git commit, the run file's text), the GPU steppers supplied (used when the file says `[device] kind = "gpu"`),
/// resumable from `out/checkpoints/`. Progress lines go to `log`. The error says its kind
/// ([`roemer_core::Error`]); its text is what `roemer run` prints.
pub fn run_file(rf: &roemer_core::run::runfile::RunFile, text: &str, name: &str, out: &Path, log: impl FnMut(&str)) -> roemer_core::Result<()> {
    run_file_with(rf, text, name, out, None, None, log)
}

/// [`run_file`], branched from another run's checkpoint `from` when given (`roemer run --from`; used only when the run
/// has no checkpoint of its own, else it resumes from that), with the pieces of a program's extensions (`registry`: the
/// registry the file was parsed with, [`roemer_core::run::runfile::parse_with`]; `None`: the built-in pieces).
pub fn run_file_with(rf: &roemer_core::run::runfile::RunFile, text: &str, name: &str, out: &Path, from: Option<&Path>, registry: Option<std::sync::Arc<Registry>>, mut log: impl FnMut(&str)) -> roemer_core::Result<()> {
    outputs::of_a_run(out, name, rf.inputs.iter().map(|i| Path::new(&i.path))).map_err(Error::output)?;
    if rf.device.is_gpu() {
        card_here()?;
    }
    if GIT_COMMIT == "unknown" {
        log(UNKNOWN_COMMIT);
    }
    let attrs = attributes(text);
    let mut opts = roemer_gpu::gpu_options().branch_from(from.map(Path::to_path_buf));
    if let Some(r) = registry {
        opts = opts.registry(r);
    }
    roemer_core::run::runner::run_with(rf, name, out, &attrs, &opts, log)
}

/// The attributes that every run gives its output.
fn attributes(text: &str) -> [(&'static str, &str); 4] {
    const FORMAT: &str = "4";
    const _: () = assert!(roemer_core::run::runfile::FORMAT == 4);
    [("format", FORMAT), ("version", env!("CARGO_PKG_VERSION")), ("git_commit", GIT_COMMIT), ("run_file", text)]
}

/// Run a generalized harmonic run file (`[evolution] formulation = "gh"`) as [`run_file_with`] does.
pub fn run_gh(text: &str, name: &str, out: &Path, from: Option<&Path>, mut log: impl FnMut(&str)) -> roemer_core::Result<()> {
    if roemer_core::spacetime::gh::runfile::parse(text).map_err(Error::run_file)?.device == "gpu" {
        card_here()?;
    }
    let device: std::sync::Arc<dyn roemer_core::spacetime::gh::run::GhDevice> = std::sync::Arc::new(roemer_gpu::gh::GhGpu);
    let opts = roemer_core::run::runner::RunOptions::default().branch_from(from.map(Path::to_path_buf));
    roemer_core::spacetime::gh::run::run(text, name, out, &attributes(text), Some(device), &opts, &mut log)
}

/// Run a scalar–Gauss–Bonnet run file (`system = "scalar_gauss_bonnet"`) as [`run_file_with`] does.
pub fn run_sgb(text: &str, name: &str, out: &Path, from: Option<&Path>, mut log: impl FnMut(&str)) -> roemer_core::Result<()> {
    if roemer_core::spacetime::sgb::runfile::parse(text).map_err(Error::run_file)?.device == "gpu" {
        card_here()?;
    }
    let device: std::sync::Arc<dyn roemer_core::spacetime::sgb::run::SgbDevice> = std::sync::Arc::new(roemer_gpu::sgb::SgbGpu);
    let opts = roemer_core::run::runner::RunOptions::default().branch_from(from.map(Path::to_path_buf));
    roemer_core::spacetime::sgb::run::run(text, name, out, &attributes(text), Some(device), &opts, &mut log)
}

/// The warning of a run made by a program that does not know its git commit (built from a copy without git and
/// without `ROEMER_GIT_COMMIT`): its output would not say which program made it.
pub const UNKNOWN_COMMIT: &str = "warning: this roemer does not know the git commit it was built from (git_commit = \"unknown\" in the output, so the results cannot say which program made them); for a research or reproduction run, build it with ROEMER_GIT_COMMIT=<commit> set (e.g. ROEMER_GIT_COMMIT=$(git rev-parse --short=12 HEAD) where the repository is)";

/// What `roemer` says when a run file asks for the GPU and none can be used: with the driver's reason.
fn no_gpu(why: &str) -> String {
    format!("[device] kind = \"gpu\": no usable graphics card found on this machine ({why}); set [device] kind = \"cpu\" to run on the processor")
}

/// An error, with the driver's reason, when no GPU can be opened here.
fn card_here() -> roemer_core::Result<()> {
    why_no_gpu().map_or(Ok(()), |why| Err(Error::device(no_gpu(&why))))
}

/// Whether a GPU can be opened here.
pub fn gpu_usable() -> bool {
    why_no_gpu().is_none()
}

/// Why no GPU can be opened here, in the driver's words; None when one can.
#[doc(hidden)]
pub fn why_no_gpu() -> Option<String> {
    roemer_gpu::why_no_gpu()
}

/// `--gpus` and `--computers` for a kind of run evolved on the first card only.
fn one_card(given: &[&Option<Cards>], what: &str) -> Result<(), String> {
    given.iter().find_map(|c| c.as_ref()?.refused_for(what)).map_or(Ok(()), Err)
}

/// `rf` on the cards of `--gpus` and `--computers`, if given, instead of its own.
fn with_cards(mut rf: roemer_core::run::runfile::RunFile, gpus: &Option<Cards>, computers: &Option<Cards>) -> Result<roemer_core::run::runfile::RunFile, String> {
    if let Some(c) = gpus {
        if !rf.device.is_gpu() {
            return Err("--gpus needs [device] kind = \"gpu\" in the run file".into());
        }
        rf.device.cards.which = c.which.clone();
    }
    if let Some(c) = computers {
        if !rf.device.is_gpu() {
            return Err("--computers needs [device] kind = \"gpu\" in the run file".into());
        }
        rf.device.cards.computers = c.computers.clone();
    }
    match roemer_core::run::cards::refusal(&rf) {
        Some(e) => Err(e),
        None => Ok(rf),
    }
}

/// `--measure`: time these cards of this computer and write their numbers to `to`, for `[device] machine_file`.
fn write_numbers(to: &Path, cards: Cards) -> Result<(), String> {
    let (set, notes) = roemer_gpu::multi::run::measure(&cards)?;
    let head = "# measured by roemer check --measure; for [device] machine_file = \"…\" in a run file. Any number may be changed.\n\n";
    std::fs::write(to, format!("{head}{}", set.to_text())).map_err(|e| format!("{}: {e}", to.display()))?;
    println!("measured {} card{}: {}", set.cards.len(), if set.cards.len() == 1 { "" } else { "s" }, to.display());
    notes.iter().for_each(|n| eprintln!("{n}"));
    Ok(())
}

/// `listen` until it works, every `wait`; the error is said once.
fn until_it_works<T>(mut listen: impl FnMut() -> Result<T, String>, wait: std::time::Duration, mut say: impl FnMut(&str)) -> T {
    let mut said = false;
    loop {
        match listen() {
            Ok(v) => return v,
            Err(e) if !said => say(&format!("roemer assist: {e}; is the cable out? Trying again every {} s", wait.as_secs())),
            Err(_) => {}
        }
        said = true;
        std::thread::sleep(wait);
    }
}

/// `roemer assist`.
fn assist(args: &[String]) -> Result<(), Failed> {
    use roemer_gpu::multi::{pair::Assistant, Patience};
    let (mut listen, mut from, mut cards, mut again) = (None, None, Cards::default(), false);
    let other = arguments(args, "address", |a, val| {
        match a {
            "--again" => again = true,
            "--listen" => listen = Some(val()?),
            "--from" => from = Some(val()?),
            "--gpus" => cards.set_from_argument(&val()?)?,
            _ => return Ok(false),
        }
        Ok(true)
    })?;
    if let Some(a) = other {
        return Err(Failed::Arguments(format!("unexpected argument '{a}'")));
    }
    let listen = &listen.ok_or(Failed::Arguments("--listen ADDRESS:PORT is needed".into()))?;
    let from = &from.ok_or(Failed::Arguments("--listen needs --from ADDRESS, the computer with the run: the connection is neither encrypted nor signed".into()))?;
    cards.numbers(roemer_gpu::device::card_count())?;
    let mut served = false;
    loop {
        // (at the first time an error is a wrong address; later the address went away with the cable)
        let here = if served { until_it_works(|| Assistant::listen(listen, from), std::time::Duration::from_secs(3), |l| eprintln!("{l}")) } else { Assistant::listen(listen, from)? };
        served = true;
        println!("listening on {} for a run from {from}", here.address()?);
        let done = here.one_run(&cards, Patience::default(), &mut |l| println!("{l}"));
        match done {
            Err(e) if again => eprintln!("roemer assist: {e}"),
            Err(e) => return Err(e.into()),
            Ok(()) => println!("the run is over"),
        }
        if !again {
            return Ok(());
        }
        // (an error that comes back at once must not spin)
        std::thread::sleep(std::time::Duration::from_millis(200));
    }
}

/// The memory this machine has available, in GB (Linux: `MemAvailable` of /proc/meminfo; None elsewhere).
fn available_memory_gb() -> Option<f64> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|l| l.starts_with("MemAvailable:"))?;
    let kb: f64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024.0 / 1e9)
}

/// A run file that this program reads itself.
enum Own {
    /// Of most systems.
    Main(Box<roemer_core::run::runfile::RunFile>),
    Gh(Box<roemer_core::spacetime::gh::runfile::GhRunFile>),
    Sgb(Box<roemer_core::spacetime::sgb::runfile::SgbRunFile>),
}

impl Own {
    /// Read `text`, a file in `folder`, with the cards of `--gpus` and `--computers` in place of its own.
    fn read(text: &str, folder: &Path, registry: &Registry, gpus: &Option<Cards>, computers: &Option<Cards>) -> Result<Self, String> {
        use roemer_core::spacetime::{gh, sgb};
        if gh::runfile::is_gh(text) {
            let rf = gh::runfile::parse(text)?;
            one_card(&[gpus, computers], "generalized harmonic runs")?;
            Ok(Self::Gh(rf.into()))
        } else if sgb::runfile::is_sgb(text) {
            let rf = sgb::runfile::parse(text)?;
            one_card(&[gpus, computers], "scalar–Gauss–Bonnet runs")?;
            Ok(Self::Sgb(rf.into()))
        } else {
            let rf = roemer_core::run::runfile::parse_in(text, folder, registry).map_err(|e| e.to_string())?;
            Ok(Self::Main(with_cards(rf, gpus, computers)?.into()))
        }
    }

    fn main(&self) -> Option<&roemer_core::run::runfile::RunFile> {
        match self {
            Self::Main(rf) => Some(rf),
            _ => None,
        }
    }

    /// The files that the run reads, besides its run file.
    fn inputs(&self) -> &[roemer_core::run::runfile::Input] {
        self.main().map_or(&[], |rf| &rf.inputs)
    }

    fn full_text(&self) -> &str {
        match self {
            Self::Main(rf) => &rf.full_text,
            Self::Gh(rf) => &rf.full_text,
            Self::Sgb(rf) => &rf.full_text,
        }
    }

    /// What the output of the run `name` in `out` means for this run.
    fn before(&self, out: &Path, name: &str) -> roemer_core::Result<Before> {
        let identity = match self {
            Self::Main(rf) => &rf.identity,
            Self::Gh(rf) => &rf.identity,
            Self::Sgb(rf) => &rf.identity,
        };
        finished::before(out, name, identity, self.inputs(), env!("CARGO_PKG_VERSION"))
    }

    fn run(&self, text: &str, name: &str, out: &Path, from: Option<&Path>, registry: &std::sync::Arc<Registry>) -> roemer_core::Result<()> {
        let say = |l: &str| println!("{l}");
        match self {
            Self::Main(rf) => run_file_with(rf, text, name, out, from, Some(registry.clone()), say),
            Self::Gh(_) => run_gh(text, name, out, from, say),
            Self::Sgb(_) => run_sgb(text, name, out, from, say),
        }
    }
}

/// `roemer run` of one file: skipped when it is completed, unless `rerun`; branched from the checkpoint `from`.
fn run_own(rf: &Own, text: &str, name: &str, out: &Path, from: Option<&Path>, rerun: bool, registry: &std::sync::Arc<Registry>) -> roemer_core::Result<()> {
    if rerun {
        finished::forget(out, name);
    } else {
        // (a completed run that kept its checkpoint here: the branch would go on from that one instead)
        if let (Some(_), Some(kept)) = (from, finished::kept_checkpoint(out, name)) {
            return Err(Error::checkpoint(format!("{}: the run {name} in this folder is completed and kept its checkpoint; give the branch another --out folder or another file name (it writes an output of its own)", kept.display())));
        }
        match rf.before(out, name)? {
            Before::Done(why) if from.is_none() => {
                println!("== {name}: {why}");
                return Ok(());
            }
            Before::Unknown(why) => return Err(Error::output(why)),
            Before::Replaces(what) | Before::Done(what) => println!("== {name}: {what}"),
            Before::Nothing => {}
        }
    }
    rf.run(text, name, out, from, registry)
}

/// The extensions `roemer` itself is built with: none.
pub fn builtin_extensions() -> Vec<&'static dyn Extension> {
    Vec::new()
}

/// The message about a text that nothing reads.
#[doc(hidden)]
pub fn not_a_run_file(text: &str) -> String {
    use roemer_core::run::runfile;
    match runfile::format_of(text) {
        // (the reader's own message names the release that reads the older formats)
        Some(_) => runfile::parse(text).err().map(|e| e.to_string()).unwrap_or_default(),
        None => format!("not a run file (`format = {}` is missing), and no extension reads it", runfile::FORMAT),
    }
}

/// What `roemer extensions` prints: each extension's line, its pieces of run files (initial-data kinds,
/// tables, observers, with their keys) and whether it reads run files of its own.
pub fn extensions_listing(extensions: &[&dyn Extension], registry: &Registry) -> String {
    let mut s = String::new();
    if extensions.is_empty() {
        s += "no extensions (a program of your own can have them: roemer::cli::main_with)\n";
    }
    for p in extensions {
        s += &format!("{}: {}\n", p.name(), p.about());
        for piece in registry.pieces_of(p.name()) {
            s += &format!("  {piece}\n");
        }
    }
    s
}

/// The whole program: `args` without the program name, and the extensions it reads other run files with.
pub fn main_with(args: Vec<String>, extensions: &[&dyn Extension]) -> ExitCode {
    let Some(cmd) = args.first() else {
        eprintln!("{}", in_lines(USAGE));
        return ExitCode::from(2);
    };
    if cmd == "--version" || cmd == "-V" {
        if let Some(a) = args.get(1).filter(|a| *a != "--help" && *a != "-h") {
            return misuse(cmd, &format!("unexpected argument '{a}'"));
        }
        println!("roemer {} (git commit {GIT_COMMIT})", env!("CARGO_PKG_VERSION"));
        return ExitCode::SUCCESS;
    }
    if cmd != "cluster" && args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{}", in_lines(&usage_of(cmd)));
        return ExitCode::SUCCESS;
    }
    if cmd == "cluster" {
        #[cfg(feature = "cluster")]
        return crate::cluster::main_with(args[1..].to_vec());
        #[cfg(not(feature = "cluster"))]
        {
            eprintln!("roemer cluster: this roemer is built without the `cluster` feature (on by default: cargo install roemer)");
            return ExitCode::from(2);
        }
    }
    // the pieces of run files: the built-in ones and the extensions' (a name registered twice stops here)
    let registry = match Registry::with(extensions) {
        Ok(r) => std::sync::Arc::new(r),
        Err(e) => {
            eprintln!("roemer: {e}");
            return ExitCode::from(2);
        }
    };
    if cmd == "extensions" {
        if let Some(a) = args.get(1) {
            return misuse(cmd, &if a.starts_with('-') { format!("unknown option '{a}'") } else { format!("unexpected argument '{a}'") });
        }
        print!("{}", extensions_listing(extensions, &registry));
        return ExitCode::SUCCESS;
    }
    if cmd == "testbed" {
        return testbed(&args[1..]);
    }
    if cmd == "lorene-points" || cmd == "fuka-points" {
        return ended(cmd, lorene_points(&args[1..], cmd == "fuka-points"));
    }
    if cmd == "assist" {
        return ended(cmd, assist(&args[1..]));
    }
    if cmd == "waves" {
        return ended(cmd, waves(&args[1..]));
    }
    if cmd == "cce" {
        return ended(cmd, cce(&args[1..]));
    }
    if !["run", "check", "convert"].contains(&cmd.as_str()) {
        eprintln!("roemer: unknown {} '{cmd}'\n{}", if cmd.starts_with('-') { "option" } else { "command" }, in_lines(USAGE));
        return ExitCode::from(2);
    }
    let mut out = PathBuf::from("results");
    let mut files = Vec::new();
    let mut ahead = None;
    let mut from: Option<PathBuf> = None;
    let (mut gpus, mut computers): (Option<Cards>, Option<Cards>) = (None, None);
    let mut measure: Option<PathBuf> = None;
    let (mut rerun, mut data, mut full) = (false, false, false);
    let mut options = || -> Result<(), String> {
        let mut it = args[1..].iter();
        while let Some(a) = it.next() {
            let mut value = || it.next().ok_or(format!("{a} needs a value"));
            match (a.as_str(), cmd.as_str()) {
                ("--rerun", "run") => rerun = true,
                ("--data", "check") => data = true,
                ("--full", "check") => full = true,
                ("--gpus", "run" | "check") => gpus.insert(Cards::default()).set_from_argument(value()?)?,
                ("--computers", "run" | "check") => computers.insert(Cards::default()).set_computers_from_argument(value()?)?,
                ("--measure", "check") => measure = Some(PathBuf::from(value()?)),
                ("--from", "run") => from = Some(PathBuf::from(value()?)),
                ("--out", "run") => out = PathBuf::from(value()?),
                ("--prepare-ahead", "run") => {
                    ahead = Some(match value()?.as_str() {
                        "auto" => Ahead::Auto,
                        "always" => Ahead::Always,
                        "never" => Ahead::Never,
                        v => return Err(format!("--prepare-ahead {v}: auto, always or never")),
                    })
                }
                _ if a.starts_with('-') => return Err(format!("unknown option '{a}'")),
                _ => files.push(PathBuf::from(a)),
            }
        }
        Ok(())
    };
    if let Err(e) = options() {
        return misuse(cmd, &e);
    }
    // what would be passed over without a word
    let without_effect = if rerun && from.is_some() {
        Some("--rerun has no effect with --from: a branch is always a new run")
    } else if measure.is_some() && files.is_empty() && (data || computers.is_some()) {
        Some("--data and --computers need a run file")
    } else if full && (data || gpus.is_some() || computers.is_some() || measure.is_some() || files.is_empty()) {
        Some("--full prints run files with every default and does nothing else: it needs a file and takes no other option")
    } else if from.is_some() && files.len() != 1 {
        Some("--from CHECKPOINT: give exactly one run file (the branch)")
    } else if files.is_empty() && measure.is_none() {
        Some(NO_FILE)
    } else {
        None
    };
    if let Some(e) = without_effect {
        return misuse(cmd, e);
    }
    if let Some(to) = &measure {
        let free = outputs::not_an_input(to, files.iter().map(PathBuf::as_path), "give --measure another file");
        if let Err(e) = free.and_then(|_| write_numbers(to, gpus.clone().unwrap_or(Cards { which: roemer_core::run::cards::Which::All, ..Cards::default() }))) {
            eprintln!("--measure: {e}");
            return ExitCode::FAILURE;
        }
        if files.is_empty() {
            return ExitCode::SUCCESS;
        }
    }
    if cmd == "run"
        && let Err(e) = outputs::distinct(&files, &out)
    {
        eprintln!("{e}");
        return ExitCode::FAILURE;
    }
    // parse everything first: a bad file is found before hours of computing (review C5)
    let mut specs: Vec<(PathBuf, String, &dyn Extension)> = Vec::new();
    let mut own: Vec<(PathBuf, String, Own)> = Vec::new();
    let mut bad = Vec::new();
    for f in &files {
        // (this program reads its own format; other files the first extension that claims them)
        let text = match std::fs::read_to_string(f) {
            Ok(t) => t,
            Err(e) => {
                bad.push(format!("{}: {e}", f.display()));
                continue;
            }
        };
        if roemer_core::run::runfile::is_run_file(&text) {
            let folder = f.parent().unwrap_or(Path::new(""));
            match Own::read(&text, folder, &registry, &gpus, &computers) {
                Ok(mut rf) => {
                    // (what has just been measured, unless the file gives numbers of its own)
                    if let (Some(to), Own::Main(rf)) = (&measure, &mut rf) {
                        rf.device.cards.machine.get_or_insert(roemer_core::run::machine::Given::File(to.display().to_string()));
                    }
                    for n in roemer_core::run::runfile::notes(&text, folder, &registry) {
                        eprintln!("{}: note: {n}", f.display());
                    }
                    own.push((f.clone(), text, rf))
                }
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else if let Some(p) = match roemer_core::run::extension::claimant(extensions, &text) {
            Ok(p) => p,
            Err(e) => {
                bad.push(format!("{}: {e}", f.display()));
                continue;
            }
        } {
            match p.check(&name_of(f), &text).map_err(|e| e.to_string()).and_then(|_| one_card(&[&gpus, &computers], "run files of extensions")) {
                Ok(_) => specs.push((f.clone(), text, p)),
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else {
            bad.push(format!("{}: {}", f.display(), not_a_run_file(&text)));
        }
    }
    for e in &bad {
        eprintln!("{e}");
    }
    match cmd.as_str() {
        "check" if full => {
            own.iter().for_each(|(_, _, rf)| print!("{}", rf.full_text()));
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "check" => {
            let without_data = if data { " (--data does not set up the initial data of this kind of run file)" } else { "" };
            let available = available_memory_gb();
            let no_card = if own.iter().any(|(_, _, rf)| rf.main().is_some_and(|rf| rf.device.is_gpu())) { why_no_gpu() } else { None };
            for (f, _, rf) in &own {
                let name = name_of(f);
                let rf = match rf {
                    Own::Main(rf) => rf,
                    Own::Gh(rf) => {
                        println!("{name}: format {}: generalized harmonic run file{without_data}", roemer_core::run::runfile::FORMAT);
                        rf.warnings().iter().for_each(|w| println!("{name}: {w}"));
                        rf.ends_beside().iter().for_each(|e| println!("{name}: the run ends at t = {e}"));
                        println!("{name}: no suggestions: there are none yet for this kind of run file");
                        continue;
                    }
                    Own::Sgb(rf) => {
                        println!("{name}: format {}: scalar–Gauss–Bonnet run file{without_data}", roemer_core::run::runfile::FORMAT);
                        rf.ends_beside().iter().for_each(|e| println!("{name}: the run ends at t = {e}"));
                        println!("{name}: no suggestions: there are none yet for this kind of run file");
                        continue;
                    }
                };
                println!("{name}: format {}: {}", roemer_core::run::runfile::FORMAT, registry.describe(rf));
                rf.warnings().iter().for_each(|w| println!("{name}: {w}"));
                // when the outer edge can be felt, and where (data that cannot be read are refused below)
                roemer_core::run::runner::first_signal::lines(rf, &registry).unwrap_or_default().iter().for_each(|l| println!("{name}: {l}"));
                // the layout is allocated (not filled) to be checked, the initial data only with --data: a file meant
                // for a larger machine can be checked here
                let need = registry.memory_estimate_gb(rf);
                let fits = available.is_none_or(|a| need <= a);
                if let (false, Some(a)) = (fits, available) {
                    println!("{name}: warning: the run needs about {need:.1} GB, this machine has {a:.1} GB available: checked without laying out its boxes{}", if data { " (and without its initial data)" } else { "" });
                }
                if let (true, Some(why)) = (rf.device.is_gpu(), &no_card) {
                    println!("{name}: warning: {}; roemer run stops on this file here", no_gpu(why));
                }
                if rf.device.is_gpu() {
                    match roemer_gpu::multi::run::check(rf, &registry) {
                        Ok(lines) => lines.iter().for_each(|l| println!("{name}: {l}")),
                        Err(e) => {
                            bad.push(format!("{name}: {e}"));
                            eprintln!("{}", bad.last().unwrap());
                        }
                    }
                }
                let r = match (fits, data) {
                    (false, _) => registry.validate(rf),
                    (true, false) => registry.check_layout(rf),
                    (true, true) => registry
                        .check_layout(rf)
                        .and_then(|_| roemer_core::run::runner::initial_masses(rf, &registry))
                        .map(|masses| masses.iter().flat_map(|m| std::iter::once(m.line()).chain(m.warning())).for_each(|said| println!("{name}: {said}"))),
                };
                match r {
                    Err(e) => {
                        bad.push(format!("{name}: {e}"));
                        eprintln!("{}", bad.last().unwrap());
                    }
                    // (what the run's log will say before its first step)
                    Ok(_) => {
                        roemer_core::run::runner::notes_before(rf).iter().for_each(|w| println!("{name}: {w}"));
                        roemer_core::run::runfile::suggestion_lines(rf).iter().for_each(|l| println!("{name}: {l}"));
                    }
                }
            }
            for (f, text, p) in &specs {
                // checked while reading; print the extension's description
                if let Ok(d) = p.check(&name_of(f), text) {
                    println!("{}: {}: {d}{without_data}", name_of(f), p.name());
                }
            }
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "convert" => {
            for (f, _, _) in &own {
                println!("{}: nothing to convert (this command rewrites the older files of extensions)", f.display());
            }
            for (f, text, p) in &specs {
                let target = f.with_extension("toml");
                match p.convert(text) {
                    None => println!("{}: nothing to convert ({})", f.display(), p.name()),
                    Some(Err(e)) => {
                        bad.push(format!("{}: {e}", f.display()));
                        eprintln!("{}", bad.last().unwrap());
                    }
                    Some(Ok(new)) => {
                        let free = outputs::not_an_input(&target, files.iter().map(PathBuf::as_path), "rename the file that is read first");
                        if let Err(e) = free.and_then(|_| std::fs::write(&target, new).map_err(|e| format!("{}: {e}", target.display()))) {
                            bad.push(e);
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
            for (f, _, rf) in &own {
                let read = [f.as_path()].into_iter().chain(from.as_deref()).chain(rf.inputs().iter().map(|i| Path::new(&i.path)));
                if let Err(e) = outputs::of_a_run(&out, &name_of(f), read) {
                    eprintln!("{}: {e}", f.display());
                    bad.push(e);
                }
            }
            if !bad.is_empty() {
                eprintln!("nothing run: fix the files above first");
                return ExitCode::FAILURE;
            }
            if ahead.is_some() && specs.is_empty() {
                return misuse(cmd, "--prepare-ahead is for run files that an extension reads, and none is given");
            }
            let ahead = ahead.unwrap_or(Ahead::Auto);
            if from.is_some() && own.is_empty() {
                eprintln!("roemer run --from: a run file that an extension reads cannot branch");
                return ExitCode::FAILURE;
            }
            let mut failed = Vec::new();
            for (f, text, rf) in &own {
                let name = name_of(f);
                if let Err(e) = run_own(rf, text, &name, &out, from.as_deref(), rerun, &registry) {
                    eprintln!("== {name} failed: {e}");
                    failed.push(name);
                }
            }
            // extension run files; while one evolves on the GPU, the next one's initial data are prepared on the
            // processor (roadmap 3w-a): one file ahead, so at most one extra state in memory
            let threads = rayon::current_num_threads();
            std::thread::scope(|scope| {
                let mut pending: Option<(usize, std::thread::ScopedJoinHandle<'_, Option<roemer_core::Result<Prepared>>>)> = None;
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
                        Some(Ok(Some(Err(e)))) => Err(e.prefixed("preparing its initial data")),
                        Some(Err(_)) => Err("preparing its initial data: panic".into()),
                    }));
                    match r {
                        Ok(Ok(())) => {}
                        Ok(Err(e)) => {
                            eprintln!("== {name} failed: {e}");
                            failed.push(name);
                        }
                        Err(_) => {
                            eprintln!("== {name} failed (panic); continuing with the next file");
                            failed.push(name);
                        }
                    }
                }
            });
            if failed.is_empty() {
                ExitCode::SUCCESS
            } else {
                eprintln!("== failed: {}", failed.join(", "));
                a_run_failed()
            }
        }
        _ => unreachable!("the commands are checked above"),
    }
}

/// `roemer lorene-points FILE.toml [--out POINTS]`: the points at which `lorene-export` evaluates a LORENE data set
/// for this run file; `roemer fuka-points` (`fuka`): those at which `fuka-export` evaluates a FUKA data
/// set (the same points, in km with the IAU's G M_sun).
fn lorene_points(args: &[String], fuka: bool) -> Result<(), Failed> {
    let kind = if fuka { "fuka" } else { "lorene" };
    let mut out = None;
    let file = arguments(args, "run file", |a, val| {
        match a {
            "--out" => out = Some(PathBuf::from(val()?)),
            _ => return Ok(false),
        }
        Ok(true)
    })?;
    let file = PathBuf::from(file.ok_or(Failed::Arguments(NO_FILE.into()))?);
    let text = std::fs::read_to_string(&file).map_err(|e| format!("{}: {e}", file.display()))?;
    let rf = roemer_core::run::runfile::parse_in(&text, file.parent().unwrap_or(Path::new("")), Registry::builtin()).map_err(|e| format!("{}: {e}", file.display()))?;
    if let (true, Some(hole)) = (fuka, roemer_core::initial_data::fuka_hole::HoleSpec::of(&rf)) {
        let out = out.unwrap_or_else(|| Path::new(&hole.file).with_extension("points"));
        outputs::not_an_input(&out, [&file, Path::new(&hole.file)], ANOTHER_OUT)?;
        let pts = hole.points(&rf).map_err(|e| format!("{}: {e}", file.display()))?;
        roemer_core::initial_data::lorene::write_points_in(&out, &pts, roemer_core::initial_data::fuka::km_per_unit())?;
        println!("{}: {} points written to {} (with those on the spheres about the horizon, for the filling inside)", name_of(&file), pts.len(), out.display());
        println!("next: fuka-export -j 4 BH_TOTAL_BC.info {} {}   (the hole of FUKA 3, its .dat beside it; see the guide)", out.display(), hole.file);
        return Ok(());
    }
    let Some(spec) = rf.initial_data.imported() else {
        return Err(format!("{}: [initial_data] kind is not \"{kind}\"", file.display()).into());
    };
    if spec.kind() != kind {
        return Err(format!("{}: [initial_data] kind = \"{}\": use roemer {}-points", file.display(), spec.kind(), spec.kind()).into());
    }
    let out = out.unwrap_or_else(|| Path::new(&spec.file).with_extension("points"));
    outputs::not_an_input(&out, [&file, Path::new(&spec.file)], ANOTHER_OUT)?;
    let pts = roemer_core::run::import_points::points_of(&rf)?;
    if fuka {
        roemer_core::initial_data::lorene::write_points_in(&out, &pts, roemer_core::initial_data::fuka::km_per_unit())?;
    } else {
        roemer_core::initial_data::lorene::write_points(&out, &pts)?;
    }
    println!("{}: {} points written to {}", name_of(&file), pts.len(), out.display());
    if fuka {
        println!("next: fuka-export -j 4 ID.info {} {}   (ID.info: the FUKA data set, its ID.dat beside it; see the guide)", out.display(), spec.file);
    } else {
        println!("next: lorene-export -j 6 RESU.d {} {}   (RESU.d: the LORENE data set; see the guide)", out.display(), spec.file);
    }
    Ok(())
}

/// `roemer testbed`: run one testbed at each ρ (one after another) and write
/// DIR/<test>_rho<ρ>.csv (atomically, at the end; `.partial` while running) and a
/// `.provenance.txt` with the settings.
fn testbed(args: &[String]) -> ExitCode {
    use roemer_core::spacetime::chi_floor::{FloorRecord, CHI_FLOOR_ATTR};
    use roemer_core::spacetime::testbeds::{run_with, Testbed, TestbedGauge, TestbedRow, TestbedRun};
    use roemer_core::spacetime::z4c::{DissipationWeight, RicciGamma};
    use std::io::Write;
    let (mut rhos, mut t_end, mut every, mut eps_ko, mut kappa1, mut out) = (vec![1usize, 2, 4], 1000.0, 10.0, 0.0, 0.0, PathBuf::from("results"));
    let mut divide_by_lapse = false;
    let mut gauge = TestbedGauge::Specified;
    let mut formulation = roemer_core::spacetime::z4c::Formulation::Z4c;
    let mut impose = false;
    let mut ricci = RicciGamma::Evolved;
    let mut weight = DissipationWeight::One;
    let test = arguments(args, "testbed", |a, val| {
        match a {
            "--rho" => rhos = val()?.split(',').map(|r| number(a, r.to_string())).collect::<Result<_, _>>()?,
            "--t-end" => t_end = number(a, val()?)?,
            "--every" => every = number(a, val()?)?,
            "--ko" => eps_ko = number(a, val()?)?,
            "--kappa1" => kappa1 = number(a, val()?)?,
            "--divide-by-lapse" => divide_by_lapse = number(a, val()?)?,
            "--impose-algebraic-constraints" => impose = number(a, val()?)?,
            "--ricci-gamma" => ricci = val().and_then(|v| RicciGamma::parse(&v).ok_or(format!("--ricci-gamma {v}: evolved or from_metric")))?,
            "--dissipation-weight" => weight = val().and_then(|v| DissipationWeight::parse(&v).ok_or(format!("--dissipation-weight {v}: one or sqrt_chi")))?,
            "--gauge" => gauge = val().and_then(|v| TestbedGauge::parse(&v).ok_or(format!("--gauge {v}: specified, puncture or puncture-ch")))?,
            "--scheme" => formulation = val().and_then(|v| roemer_core::spacetime::z4c::Formulation::parse(&v).ok_or(format!("--scheme {v}: z4c, ccz4, z4cc or bssn")))?,
            "--out" => out = PathBuf::from(val()?),
            _ => return Ok(false),
        }
        Ok(true)
    });
    let test = test.and_then(|t| {
        // (the run is `t_end / every` outputs long: another ratio would end at another time than it says)
        let outputs: f64 = t_end / every;
        if !(every > 0.0 && outputs >= 1.0 && (outputs - outputs.round()).abs() < 1e-9 * outputs) || rhos.contains(&0) {
            return Err(Failed::Arguments(format!("--t-end {t_end} must be a whole number of --every {every}, both positive, and --rho at least 1")));
        }
        if ricci == RicciGamma::FromMetric && let Some(why) = RicciGamma::refused_with(formulation) {
            return Err(Failed::Arguments(format!("--ricci-gamma is a choice of --scheme z4c only: {why}")));
        }
        if weight != DissipationWeight::One && eps_ko == 0.0 {
            return Err(Failed::Arguments(format!("--dissipation-weight {} has no effect without a dissipation: give --ko too", weight.name())));
        }
        let t = t.ok_or(Failed::Arguments("give a testbed".into()))?;
        Testbed::parse(&t).ok_or(Failed::Arguments(format!("unknown testbed '{t}'; use robust-stability, linear-wave, gauge-wave-A, shifted-gauge-wave-A (e.g. 0.01), gowdy-expanding or gowdy-collapsing")))
    });
    let test = match test {
        Ok(t) => t,
        Err(e) => return ended("testbed", Err(e)),
    };
    let weighted = weight != DissipationWeight::One;
    if let Err(e) = std::fs::create_dir_all(&out) {
        eprintln!("{}: {e}", out.display());
        return ExitCode::FAILURE;
    }
    let mut status = ExitCode::SUCCESS;
    for rho in rhos {
        // the formulation appears in the name only when it is not the default, so Z4c names are unchanged
        let sname = if formulation == roemer_core::spacetime::z4c::Formulation::Z4c { String::new() } else { format!("_{}", formulation.name()) };
        let iname = format!("{}{}{}", if impose { "_imposed" } else { "" }, if ricci == RicciGamma::FromMetric { "_ricci-from-metric" } else { "" }, if weighted { "_weighted" } else { "" });
        let name = format!("{}_{}{sname}{iname}_rho{rho}", test.name(), gauge.name());
        let r = TestbedRun { test, rho, t_end, every, eps_ko, kappa1, divide_by_lapse, gauge, formulation };
        let partial = out.join(format!("{name}.csv.partial"));
        let mut f = match std::fs::File::create(&partial) {
            Ok(f) => std::io::BufWriter::new(f),
            Err(e) => {
                eprintln!("{}: {e}", partial.display());
                return ExitCode::FAILURE;
            }
        };
        // the first failure to write, reported at the end: the rows are on the screen, but not in the file
        let mut written = writeln!(f, "{}", TestbedRow::HEADER);
        let start = std::time::Instant::now();
        let mut warned = false;
        let mut floor: Option<FloorRecord> = None;
        let res = run_with(&r, |p| p.with_impose_algebraic_constraints(impose).with_ricci_gamma(ricci).with_dissipation_weight(weight), |row| {
            if !warned && let Some(w) = r.damping_load(row.alpha_max).and_then(|l| l.warning()) {
                println!("{name}: t = {}: {w}", row.t);
                warned = true;
            }
            if floor.is_none() && let Some(w) = row.chi_floor.warning() {
                println!("{name}: t = {}: {w}", row.t);
            }
            floor = FloorRecord::with(floor, row.t, &row.chi_floor);
            if written.is_ok() {
                written = writeln!(f, "{}", row.csv()).and_then(|_| f.flush());
            }
            println!("{name}: t = {:>7.1}  H∞ {:.3e}  H2 {:.3e}  error {:.3e}  α ∈ [{:.6}, {:.6}]", row.t, row.hamiltonian_linf, row.hamiltonian_l2, row.error, row.alpha_min, row.alpha_max);
        });
        drop(f);
        let end = match &res {
            Ok(()) => format!("completed to t = {t_end}"),
            Err(e) => {
                status = a_run_failed();
                format!("ended at {e}")
            }
        };
        let secs = start.elapsed().as_secs_f64();
        if res.is_ok() {
            println!("== {name}: {end} in {secs:.0} s");
        } else {
            eprintln!("== {name}: {end} in {secs:.0} s");
        }
        let written = written.and_then(|_| std::fs::rename(&partial, out.join(format!("{name}.csv"))));
        let prov = format!(
            "roemer {} (git {})\ntestbed {}\nrho {rho} (nx = {}, dx = 1/{}), dt = {} dx, ko {eps_ko}{}, kappa1 {kappa1}{}, gauge {}, scheme {formulation:?}{}\nt_end {t_end}, output every {every}\n{}result: {end}, {secs:.0} s\n",
            env!("CARGO_PKG_VERSION"), GIT_COMMIT, test.name(), 50 * rho, 50 * rho, test.courant(), if weighted { " times sqrt(chi)" } else { "" }, if divide_by_lapse { " / lapse" } else { "" }, gauge.name(), format!("{}{}", if impose { ", algebraic constraints imposed after every step" } else { "" }, if ricci == RicciGamma::FromMetric { ", Gamma of the metric in the Ricci tensor" } else { "" }),
            floor.map_or(String::new(), |f| format!("{CHI_FLOOR_ATTR}: {}\n", f.text()))
        );
        if let Err(e) = written.and_then(|_| std::fs::write(out.join(format!("{name}.provenance.txt")), prov)) {
            eprintln!("== {name}: its files in {} could not be written: {e}", out.display());
            status = a_run_failed();
        }
    }
    status
}

/// `roemer cce`, the core's command, once its output is known not to be the file that it reads.
fn cce(args: &[String]) -> Result<(), Failed> {
    let mut out = None;
    let words = if args.first().is_some_and(|a| a == "memory") { &args[1..] } else { args };
    // (each of its options has a value; what is wrong with them the command itself says)
    let file = arguments(words, "file", |a, val| {
        let v = val()?;
        if a == "--out" {
            out = Some(PathBuf::from(v));
        }
        Ok(true)
    });
    if let (Ok(Some(file)), Some(out)) = (file, out) {
        outputs::not_an_input(&out, [Path::new(&file)], ANOTHER_OUT)?;
    }
    roemer_core::cce::cli::run(args)
}

/// `roemer waves`: post-process the Ψ₄ modes of a `waves` observer (see `roemer_core::analysis::waveforms::analyse`).
fn waves(args: &[String]) -> Result<(), Failed> {
    let (mut mass, mut series, mut order, mut omega0, mut out) = (None, "waves".to_string(), 2usize, None, None);
    let mut formula = false;
    let file = arguments(args, "run's output", |a, val| {
        match a {
            "--method" => {
                formula = match val()?.as_str() {
                    "formula" => true,
                    "polynomial" => false,
                    m => return Err(format!("--method {m}: polynomial or formula")),
                }
            }
            "--mass" => mass = Some(number(a, val()?)?),
            "--series" => series = val()?,
            "--order" => order = number(a, val()?)?,
            "--omega0" => omega0 = Some(number(a, val()?)?),
            "--out" => out = Some(val()?),
            _ => return Ok(false),
        }
        Ok(true)
    })?;
    let file = file.ok_or(Failed::Arguments("give a run's output".into()))?;
    let mass: f64 = mass.ok_or(Failed::Arguments("--mass M (the total mass, for the areal radius and the retarded time) is required".into()))?;
    if let Some(to) = &out {
        outputs::not_an_input(Path::new(to), [Path::new(&file)], ANOTHER_OUT)?;
    }
    let o = roemer_core::run::output::RunOutput::read(Path::new(&file))?;
    let s = o.series(&series).ok_or(format!("{file}: no series '{series}'"))?;
    let vectors = roemer_core::analysis::psi4::Psi4Vectors::of(&o).map_err(|e| format!("{file}: {e}"))?;
    let w = roemer_core::analysis::waveforms::analyse(s, vectors, mass, order, omega0)?;
    if w.resampled {
        println!("{file}: uneven sample times, resampled to an even grid (4-point Lagrange)");
    }
    println!(
        "{file}: series {series}, radii {:?}, l ≤ {}, {} samples every {}, mass {mass}, ω₀ = {:.4}",
        w.radii,
        w.l_max,
        w.times.len(),
        w.dt,
        w.omega0
    );
    println!(
        "  angular vectors of Ψ₄: {vectors}{}",
        if vectors == roemer_core::analysis::psi4::Psi4Vectors::Orthonormal { "" } else { " (Ψ₄ taken with flat vectors is divided by (1 + M/2r)⁴ here)" }
    );
    for (k, rad) in w.radii.iter().enumerate() {
        println!("  r = {rad}: E_rad = {:.6e}, J_z,rad = {:.6e}", w.e_rad[k], w.j_z[k]);
    }
    let one = &w.one_sphere;
    for (k, rad) in w.radii.iter().enumerate() {
        println!(
            "  at infinity from r = {rad} (formula, order 1 | 2): E_rad = {:.6e} | {:.6e}, J_z,rad = {:.6e} | {:.6e}",
            one.e_rad[0][k], one.e_rad[1][k], one.j_z[0][k], one.j_z[1][k]
        );
    }
    match &w.extrapolated {
        Some(x) => println!("  extrapolated (order {order}): E_rad = {:.6e}, J_z,rad = {:.6e}", x.e_rad, x.j_z),
        None if w.radii.len() <= order => println!("  (extrapolation needs more than {order} radii)"),
        // (a note says why)
        None => {}
    }
    for n in &w.notes {
        println!("  note: {n}");
    }
    if let Some(path) = out {
        let (u, psi4, strain) = match &w.extrapolated {
            _ if formula => (&one.u, &one.psi4, &one.strain),
            Some(x) => (&x.u, &x.psi4, &x.strain),
            None => return Err(format!("{path} is not written: it holds the waves extrapolated by a polynomial of order {order}, which needs more than {order} radii with retarded times in common; --method formula needs one radius").into()),
        };
        let mut text = String::from("u");
        for (l, m) in &w.modes {
            text += &format!(",rpsi4_l{l}m{m}_re,rpsi4_l{l}m{m}_im,rh_l{l}m{m}_re,rh_l{l}m{m}_im");
        }
        text.push('\n');
        for t in 0..u.len() {
            text += &format!("{}", u[t]);
            for km in 0..w.modes.len() {
                let (p, h) = (psi4[km][t], strain[km][t]);
                text += &format!(",{:e},{:e},{:e},{:e}", p[0], p[1], h[0], h[1]);
            }
            text.push('\n');
        }
        std::fs::write(&path, text).map_err(|e| format!("{path}: {e}"))?;
        println!("  wrote {path}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The commands in the guide are commands, with options that they have.
    #[test]
    fn the_commands_in_the_guide_are_known() {
        let guide = Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/guide/src");
        if !guide.is_dir() {
            return;
        }
        let (mut bad, mut seen) = (Vec::new(), 0);
        for page in std::fs::read_dir(&guide).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|e| e == "md")) {
            let text = std::fs::read_to_string(&page).unwrap().replace("\\\n", " ");
            // (the list of folders in design.md has more than one space after the name)
            let (lines, spans) = (text.lines().filter(|l| l.starts_with("roemer ") && !l.starts_with("roemer  ")), text.split('`').filter(|c| c.starts_with("roemer ") && !c.contains('\n')));
            for line in lines.chain(spans) {
                let line = line.split('#').next().unwrap();
                let words: Vec<&str> = line.split(|c: char| c.is_whitespace() || "[]|".contains(c)).filter(|w| !w.is_empty()).collect();
                let Some(cmd) = words.get(1).filter(|w| w.starts_with(|c: char| c.is_ascii_lowercase())) else { continue };
                seen += 1;
                let usage = usage_of(cmd);
                let of_it: Vec<&str> = usage.split(|c: char| c.is_whitespace() || "[]|".contains(c)).collect();
                if usage == USAGE {
                    bad.push(format!("{}: {line}: no such command", page.display()));
                } else if *cmd != "cluster" {
                    bad.extend(words.iter().filter(|w| w.starts_with("--") && !of_it.contains(w)).map(|w| format!("{}: {line}: no option {w}", page.display())));
                }
            }
        }
        println!("{seen} commands");
        assert!(seen > 40 && bad.is_empty(), "{seen}\n{}", bad.join("\n"));
    }

    /// The message about a file that nothing reads names 0.16 for the formats that it reads (2 and 3), and for no other file.
    #[test]
    fn older_formats_are_named() {
        for old in ["format = 2\n[grid]\nspacing = 0.2\n", "format=3 # old\n"] {
            assert!(super::not_a_run_file(old).contains("roemer 0.16"), "{old}");
        }
        for other in ["format = 1\n[grid]\nh = 0.2\n", "format = 11\n", "h = 0.2\n", "some text\n", ""] {
            assert!(!super::not_a_run_file(other).contains("roemer 0.16"), "{other}");
        }
    }

    /// N-e of `plan_multi_gpu.md`: `roemer assist` without `--from`, with addresses that mean everybody, or misspelt.
    #[test]
    fn assist_says_what_it_needs() {
        let with = |a: &str| assist(&a.split_whitespace().map(str::to_string).collect::<Vec<_>>());
        for (args, says) in [("--listen 127.0.0.1:0", "--listen needs --from"), ("--from 127.0.0.1", "--listen ADDRESS:PORT"), ("--listen", "needs a value"), ("--often", "unknown option '--often'"), ("here", "'here'")] {
            let e = with(args).unwrap_err();
            assert!(matches!(&e, Failed::Arguments(m) if m.contains(says)), "{args}: {e}");
        }
        for (args, says) in [("--listen 0.0.0.0:0 --from 127.0.0.1", "every address"), ("--listen 127.0.0.1:0 --from 0.0.0.0", "every computer"), ("--listen 127.0.0.1:0 --from me", "--from me")] {
            let e = with(args).unwrap_err().to_string();
            assert!(e.contains(says) || e.contains("this machine has 0 cards"), "{args}: {e}");
        }
    }

    /// `roemer assist --again` after its address has gone with the cable: it says so once, and listens when the address is back.
    #[test]
    fn assist_waits_for_its_address() {
        let (mut tries, mut said) = (0, Vec::new());
        let listen = || {
            tries += 1;
            if tries < 5 { Err("--listen 192.168.1.2:4040: Cannot assign requested address".to_string()) } else { Ok("listening") }
        };
        assert_eq!(until_it_works(listen, std::time::Duration::from_millis(1), |l| said.push(l.to_string())), "listening");
        assert_eq!(tries, 5);
        assert!(said.len() == 1 && said[0].contains("192.168.1.2:4040: Cannot assign"), "{said:?}");
    }

    /// `--gpus` replaces the file's `[device] gpus` (not its `block_points`) for a run on the GPU that can use them, and is refused by name
    /// for every other kind.
    #[test]
    fn gpus_on_the_command_line() {
        use roemer_core::run::{cards::Which, runfile::parse};
        let gpus = |v: &str| {
            let mut c = Cards::default();
            c.set_from_argument(v).unwrap();
            Some(c)
        };
        let hole = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.25, 0.25, 0.25]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\ngpus = 2\nblock_points = 16\n";
        let cards = |given| with_cards(parse(hole).unwrap(), &given, &None).unwrap().device.cards;
        assert_eq!(cards(None).which, Which::Count(2));
        assert_eq!(cards(gpus("all")), Cards { which: Which::All, block_points: Some(16), ..Cards::default() });
        let universe = "format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 32\nspacing = 0.2\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[evolution]\nt_end = 6.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\n";
        assert_eq!(with_cards(parse(universe).unwrap(), &gpus("2"), &None).unwrap().device.cards.which, Which::Count(2));
        let cpu = parse(&hole.replace("kind = \"gpu\"\ngpus = 2\nblock_points = 16\n", "kind = \"cpu\"\n")).unwrap();
        assert!(with_cards(cpu.clone(), &gpus("2"), &None).unwrap_err().contains("--gpus needs [device] kind = \"gpu\""));
        let star = parse("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\n").unwrap();
        for v in ["2", "all", "1,"] {
            assert!(with_cards(star.clone(), &gpus(v), &None).unwrap_err().contains("stars on one level run on the first card only"), "{v}");
            for what in ["generalized harmonic runs", "scalar–Gauss–Bonnet runs", "run files of extensions"] {
                assert!(one_card(&[&gpus(v)], what).unwrap_err().contains(what), "{v}");
            }
        }
        with_cards(star.clone(), &gpus("1"), &None).unwrap();
        one_card(&[&gpus("1")], "run files of extensions").unwrap();
        one_card(&[&None], "run files of extensions").unwrap();
        // --computers
        let mut other = Cards::default();
        other.set_computers_from_argument("10.0.0.2:4040").unwrap();
        let other = Some(other);
        assert_eq!(with_cards(parse(hole).unwrap(), &None, &other).unwrap().device.cards.computers, ["10.0.0.2:4040"]);
        assert!(with_cards(cpu, &None, &other).unwrap_err().contains("--computers needs [device] kind = \"gpu\""));
        assert!(with_cards(star, &None, &other).unwrap_err().contains("stars on one level run on the first card only"));
        assert!(one_card(&[&None, &other], "run files of extensions").is_err());
        assert!(Cards::default().set_computers_from_argument("0.0.0.0:4040").unwrap_err().contains("names no computer"));
    }

    /// `--rerun` removes the checkpoint a completed run kept (`[checkpoint] keep_last`), and no other.
    #[test]
    fn a_rerun_drops_only_a_completed_runs_kept_checkpoint() {
        let dir = std::env::temp_dir().join(format!("roemer_kept_{}", std::process::id()));
        let ck = dir.join("checkpoints/a.ckpt");
        std::fs::create_dir_all(ck.parent().unwrap()).unwrap();
        std::fs::write(&ck, b"x").unwrap();
        let mut o = roemer_core::run::output::RunOutput::new();
        o.set_attr("result", "stopped at step 3");
        o.write(&dir.join("a.h5")).unwrap();
        finished::forget(&dir, "a");
        assert!(ck.exists(), "an interrupted run keeps its checkpoint");
        o.set_attr("result", "completed to t = 1");
        o.write(&dir.join("a.h5")).unwrap();
        assert!(finished::completed(&dir, "a"));
        finished::forget(&dir, "a");
        assert!(!ck.exists(), "a completed run's kept checkpoint is removed");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
