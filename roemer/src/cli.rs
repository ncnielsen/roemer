//! `roemer`: run, check and convert numerical-relativity run files.
//!
//! ```text
//! roemer run [--out DIR] [--rerun] [--gpus N|all|0,1] [--prepare-ahead auto|always|never] FILE...
//!                                    run each file (nonlinear and/or linear code); resumable:
//!                                    a run whose output DIR/NAME.h5 says it completed, with
//!                                    the same run file, is skipped (--rerun: computed again, its output
//!                                    replaced, a checkpoint it kept removed; a branch, --from, is never
//!                                    skipped); interrupted ones continue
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
//!                                    data must match (stars on refined levels)
//! roemer check [--data] [--gpus N] [--measure NUMBERS.toml] FILE...
//!                                    parse every file and report grid, train and box, the memory
//!                                    (warns when it exceeds this machine's) and the boxes' layout,
//!                                    without setting up the initial data (--data: those too); warns
//!                                    when device = "gpu" finds no usable card here;
//!                                    exits non-zero on any problem. For several cards it times them and prints the numbers
//!                                    the run is planned with, the plan and what limits it; --measure: also write
//!                                    the numbers of this computer's cards (--gpus; default all) to a file for
//!                                    `[device] machine`; then FILE may be left out
//! roemer assist --listen ADDRESS:PORT --from ADDRESS [--gpus N|all|0,1] [--again]
//!                                    lend this computer's cards to one vacuum run of the computer with the address
//!                                    given with --from (its run file or --computers names ADDRESS:PORT); --again: then
//!                                    wait for the next run. The connection is neither encrypted nor signed: use a
//!                                    direct cable or a network you trust
//! roemer upgrade [--stdout] FILE...  rewrite each format-2 run file in format 3, its comments kept (--stdout:
//!                                    print the format-3 text instead); the upgraded file is checked to read as
//!                                    the same run (the same checkpoint identities) before it is written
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
//!                                    which fuka-export evaluates the FUKA data set (km with the IAU's G M_sun)
//! roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv]
//!                                    Ψ₄ modes of a `waves` observer: radiated energy and J_z per radius,
//!                                    at infinity from each sphere (published formula) and by a
//!                                    polynomial in 1/R, the strain; CSV of u, Re/Im of R ψ_lm and R h_lm
//!                                    at infinity by the chosen method
//! roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 24] [--radial 12] [--dt 0.2] [--t-start T] [--t-end T]
//!            [--l-out 8] [--mass M] [--out FILE.h5] [--l-filter L] [--l-record L] [--n-phi N]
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
//!                                    compare NAME | compare DIR DIR (crate `numerical-relativity-cluster`)
//! ```
//!
//! Run files: format 3 (any evolution the software can do, `numerical_relativity::run::runfile`; format 2 is read as its
//! upgrade to format 3, with a note), one HDF5 output per run. Other run files are read by extensions (`numerical_relativity::run::extension::Extension`),
//! compiled in: `roemer` has each of the repository's extensions behind a cargo feature, and any program can call
//! [`main_with`] with its own list.
use numerical_relativity::run::cards::Cards;
pub use numerical_relativity::run::extension::{Extension, Prepared};
pub use numerical_relativity::run::registry::Registry;
use std::path::{Path, PathBuf};

/// The git commit this binary was built from (build.rs), for the outputs' provenance.
pub const GIT_COMMIT: &str = match option_env!("NR_GIT_COMMIT") {
    Some(c) => c,
    None => "unknown",
};

use std::process::ExitCode;

const USAGE: &str = "usage: roemer run [--out DIR] [--rerun] [--gpus N|all|0,1] [--computers ADDRESS:PORT] [--prepare-ahead auto|always|never] FILE... | roemer run [--out DIR] --from CHECKPOINT FILE.toml | roemer check [--data] [--gpus N|all|0,1] [--computers ADDRESS:PORT] [--measure NUMBERS.toml] FILE... | roemer assist --listen ADDRESS:PORT --from ADDRESS [--gpus N|all|0,1] [--again] | roemer upgrade [--stdout] FILE... | roemer convert FILE... | roemer extensions | roemer lorene-points FILE.toml [--out POINTS] | roemer fuka-points FILE.toml [--out POINTS] | roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv] | roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 24] [--radial 12] [--dt 0.2] [--t-start T] [--t-end T] [--l-out 8] [--mass M] [--out FILE.h5] [--l-filter L] [--l-record L] [--n-phi N] | roemer cce memory CCE.h5 [--mass M] [--out FILE.h5] (validated at r = 30 of one binary only) | roemer testbed TEST [--rho 1,2,4] [--t-end 1000] [--every 10] [--ko 0] [--kappa1 0] [--divide-by-lapse false] [--gauge specified|puncture|puncture-ch] [--scheme z4c|ccz4|z4cc|bssn] [--impose-algebraic-constraints false] [--out DIR] | roemer cluster add|status|dispatch|collect|run|cancel|retry|migrate|verify|compare ... | roemer --help | roemer --version";

fn usage() -> ExitCode {
    eprintln!("{USAGE}");
    ExitCode::from(2)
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
fn prepare_ahead(p: &dyn Extension, name: &str, text: &str, out: &Path, threads: usize) -> Option<Result<Prepared, String>> {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().ok()?;
    pool.install(|| p.prepare(name, text, out))
}

/// Run one parsed format-2 run file as `roemer run` does: `out/<name>.h5` with the provenance attributes (format,
/// version, git commit, the run file's text), the GPU steppers supplied (used when the file says `device = "gpu"`),
/// resumable from `out/checkpoints/`. Progress lines go to `log`. The error says its kind
/// ([`numerical_relativity::Error`]); its text is what `roemer run` prints.
pub fn run_format_2(rf: &numerical_relativity::run::runfile::RunFile, text: &str, name: &str, out: &Path, log: impl FnMut(&str)) -> numerical_relativity::Result<()> {
    run_format_2_from(rf, text, name, out, None, log)
}

/// [`run_format_2`], branched from another run's checkpoint `from` when given (`roemer run --from`; used only when
/// the run has no checkpoint of its own, else it resumes from that).
pub fn run_format_2_from(rf: &numerical_relativity::run::runfile::RunFile, text: &str, name: &str, out: &Path, from: Option<&Path>, log: impl FnMut(&str)) -> numerical_relativity::Result<()> {
    run_format_2_with(rf, text, name, out, from, None, log)
}

/// [`run_format_2_from`] with the pieces of a program's extensions (`registry`: the registry the file was parsed
/// with, [`numerical_relativity::run::runfile::parse_with`]; `None`: the built-in pieces).
pub fn run_format_2_with(rf: &numerical_relativity::run::runfile::RunFile, text: &str, name: &str, out: &Path, from: Option<&Path>, registry: Option<std::sync::Arc<Registry>>, mut log: impl FnMut(&str)) -> numerical_relativity::Result<()> {
    if rf.evolution.device == "gpu" && !gpu_usable() {
        return Err(numerical_relativity::Error::device(NO_GPU));
    }
    if GIT_COMMIT == "unknown" {
        log(UNKNOWN_COMMIT);
    }
    let version = env!("CARGO_PKG_VERSION");
    let format = numerical_relativity::run::runfile::format_of(text).unwrap_or(numerical_relativity::run::runfile::FORMAT).to_string();
    let attrs = [("format", format.as_str()), ("version", version), ("git_commit", GIT_COMMIT), ("run_file", text)];
    let mut opts = numerical_relativity_gpu::gpu_options().branch_from(from.map(Path::to_path_buf));
    if let Some(r) = registry {
        opts = opts.registry(r);
    }
    numerical_relativity::run::runner::run_with(rf, name, out, &attrs, &opts, log)
}

/// Run a GH run file (`[evolution] formulation = "gh"`) as `roemer run` does: `out/<name>.h5` with the
/// provenance attributes, resumable from `out/checkpoints/`, on the GPU when the file says so.
pub fn run_gh(text: &str, name: &str, out: &Path, mut log: impl FnMut(&str)) -> Result<(), String> {
    let gpu = numerical_relativity::spacetime::gh::runfile::parse(text)?.device == "gpu";
    if gpu && !gpu_usable() {
        return Err(NO_GPU.into());
    }
    let attrs = [("format", "3"), ("version", env!("CARGO_PKG_VERSION")), ("git_commit", GIT_COMMIT), ("run_file", text)];
    let device: std::sync::Arc<dyn numerical_relativity::spacetime::gh::run::GhDevice> = std::sync::Arc::new(numerical_relativity_gpu::gh::GhGpu);
    numerical_relativity::spacetime::gh::run::run(text, name, out, &attrs, Some(device), 30.0, &mut log)
}

/// Run a scalar–Gauss–Bonnet run file (`[evolution] formulation = "sgb"`) as [`run_gh`] does.
pub fn run_sgb(text: &str, name: &str, out: &Path, mut log: impl FnMut(&str)) -> Result<(), String> {
    let gpu = numerical_relativity::spacetime::sgb::runfile::parse(text)?.device == "gpu";
    if gpu && !gpu_usable() {
        return Err(NO_GPU.into());
    }
    let attrs = [("format", "3"), ("version", env!("CARGO_PKG_VERSION")), ("git_commit", GIT_COMMIT), ("run_file", text)];
    let device: std::sync::Arc<dyn numerical_relativity::spacetime::sgb::run::SgbDevice> = std::sync::Arc::new(numerical_relativity_gpu::sgb::SgbGpu);
    numerical_relativity::spacetime::sgb::run::run(text, name, out, &attrs, Some(device), 30.0, &mut log)
}

/// The warning of a run made by a program that does not know its git commit (built from a copy without git and
/// without `ROEMER_GIT_COMMIT`): its output would not say which program made it.
pub const UNKNOWN_COMMIT: &str = "warning: this roemer does not know the git commit it was built from (git_commit = \"unknown\" in the output, so the results cannot say which program made them); for a research or reproduction run, build it with ROEMER_GIT_COMMIT=<commit> set (e.g. ROEMER_GIT_COMMIT=$(git rev-parse --short=12 HEAD) where the repository is)";

/// What `roemer` says when a run file asks for the GPU and none can be used.
const NO_GPU: &str = "[device] kind = \"gpu\": no usable graphics card found on this machine (no CUDA driver, or no card it can open); set [device] kind = \"cpu\" to run on the processor";

/// Whether a GPU can be opened here, without the backend's panic message (the list of driver libraries it
/// tried) on the terminal.
pub fn gpu_usable() -> bool {
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let ok = std::panic::catch_unwind(numerical_relativity_gpu::gpu_available).unwrap_or(false);
    std::panic::set_hook(hook);
    ok
}

/// `--gpus` and `--computers` for a kind of run evolved on the first card only.
fn one_card(given: &[&Option<Cards>], what: &str) -> Result<(), String> {
    given.iter().find_map(|c| c.as_ref()?.refused_for(what)).map_or(Ok(()), Err)
}

/// `rf` on the cards of `--gpus` and `--computers`, if given, instead of its own.
fn with_cards(mut rf: numerical_relativity::run::runfile::RunFile, gpus: &Option<Cards>, computers: &Option<Cards>) -> Result<numerical_relativity::run::runfile::RunFile, String> {
    if let Some(c) = gpus {
        if rf.evolution.device != "gpu" {
            return Err("--gpus needs [device] kind = \"gpu\" in the run file".into());
        }
        rf.evolution.cards.which = c.which.clone();
    }
    if let Some(c) = computers {
        if rf.evolution.device != "gpu" {
            return Err("--computers needs [device] kind = \"gpu\" in the run file".into());
        }
        rf.evolution.cards.computers = c.computers.clone();
    }
    match numerical_relativity::run::cards::refusal(&rf) {
        Some(e) => Err(e),
        None => Ok(rf),
    }
}

/// `--measure`: time these cards of this computer and write their numbers to `to`, for `[device] machine`.
fn write_numbers(to: &Path, cards: Cards) -> Result<(), String> {
    let (set, notes) = numerical_relativity_gpu::multi::run::measure(&cards)?;
    let head = "# measured by roemer check --measure; for [device] machine = \"…\" in a run file. Any number may be changed.\n\n";
    std::fs::write(to, format!("{head}{}", set.to_text())).map_err(|e| format!("{}: {e}", to.display()))?;
    println!("measured {} card{}: {}", set.cards.len(), if set.cards.len() == 1 { "" } else { "s" }, to.display());
    notes.iter().for_each(|n| eprintln!("{n}"));
    Ok(())
}

/// `roemer assist`; false: its arguments are not understood.
fn assist(args: &[String]) -> Result<bool, String> {
    use numerical_relativity_gpu::multi::{pair::Assistant, Patience};
    let (mut listen, mut from, mut cards, mut again) = (None, None, Cards::default(), false);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match (a.as_str(), if a == "--again" { None } else { it.next() }) {
            ("--again", _) => again = true,
            ("--listen", Some(v)) => listen = Some(v),
            ("--from", Some(v)) => from = Some(v),
            ("--gpus", Some(v)) => cards.set_from_argument(v)?,
            _ => return Ok(false),
        }
    }
    let Some(listen) = listen else { return Ok(false) };
    let from = from.ok_or("--listen needs --from ADDRESS, the computer with the run: the connection is neither encrypted nor signed")?;
    cards.numbers(numerical_relativity_gpu::device::card_count())?;
    loop {
        let here = Assistant::listen(listen, from)?;
        println!("listening on {} for a run from {from}", here.address()?);
        let done = here.one_run(&cards, Patience::default(), &mut |l| println!("{l}"));
        match done {
            Err(e) if again => eprintln!("roemer assist: {e}"),
            Err(e) => return Err(e),
            Ok(()) => println!("the run is over"),
        }
        if !again {
            return Ok(true);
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

/// Why `roemer run` skips the run `name`, if it does: its output `out/<name>.h5` says it completed and holds the same
/// run file (`text`, or a text that reads as the same run with `registry`: a format-2 file and its format-3 upgrade).
/// Never with `--rerun`, nor with `--from` (a branch asks for a new run).
fn skip_reason(out: &Path, name: &str, text: &str, rerun: bool, branching: bool, registry: &Registry) -> Option<String> {
    if rerun || branching {
        return None;
    }
    already_completed(out, name, text, registry)
}

fn already_completed(out: &Path, name: &str, text: &str, registry: &Registry) -> Option<String> {
    let path = out.join(format!("{name}.h5"));
    let o = numerical_relativity::run::output::RunOutput::read(&path).ok()?;
    let result = o.attr("result")?;
    let same = |old: &str| {
        old == text || {
            // the run file kept in the output may have keys under their former names
            let parse = |t: &str| {
                let renamed = numerical_relativity::run::runfile::upgrade::rename_in_3(t).ok().flatten();
                numerical_relativity::run::runfile::parse_with(renamed.as_deref().unwrap_or(t), registry).ok()
            };
            parse(old).is_some_and(|a| parse(text).is_some_and(|b| a == b))
        }
    };
    (result.starts_with("completed") && o.attr("run_file").is_some_and(same)).then(|| format!("{} {result} with this run file: skipped (roemer run --rerun computes it again)", path.display()))
}

/// `--rerun` of a run whose output says it completed: the checkpoint it kept (`[checkpoint] keep_last`) is removed,
/// so that the run is computed again from the start instead of resuming at its last step.
fn drop_kept_checkpoint(out: &Path, name: &str) {
    if completed(out, name) {
        numerical_relativity::run::checkpoint::remove(&out.join(format!("checkpoints/{name}.ckpt")));
    }
}

/// Whether the output `out/<name>.h5` says the run completed.
fn completed(out: &Path, name: &str) -> bool {
    numerical_relativity::run::output::RunOutput::read(&out.join(format!("{name}.h5"))).ok().is_some_and(|o| o.attr("result").is_some_and(|r| r.starts_with("completed")))
}

/// `roemer upgrade`: each format-2 file's text in format 3 ([`numerical_relativity::run::runfile::upgrade`]), checked to read
/// as the same run as the original (the same parsed file, so the same checkpoint identities) unless the upgrade left
/// something out (its notes say what); written in place, or printed with `stdout`. In a format-3 file only the keys under
/// a former name are rewritten; without any it is left as it is.
fn upgrade(files: &[PathBuf], stdout: bool, registry: &Registry) -> ExitCode {
    use numerical_relativity::run::runfile;
    let mut failed = false;
    for f in files {
        let r = (|| -> Result<String, String> {
            let text = std::fs::read_to_string(f).map_err(|e| e.to_string())?;
            match runfile::format_of(&text) {
                Some(3) => {
                    let Some(new) = runfile::upgrade::rename_in_3(&text)? else { return Ok("already format 3".into()) };
                    runfile::parse_with(&new, registry).map_err(|e| format!("with its keys under their present names the file does not read: {e}; it is left as it was"))?;
                    if stdout {
                        print!("{new}");
                    } else {
                        std::fs::write(f, &new).map_err(|e| e.to_string())?;
                    }
                    return Ok("format 3, keys renamed (the same run)".into());
                }
                Some(2) => {}
                Some(n) => return Err(format!("format {n}: roemer upgrade reads format 2")),
                None => return Err("not a run file with `format = 2`".into()),
            }
            let before = runfile::parse_with(&text, registry)?;
            let up = runfile::upgrade::upgrade_2_to_3(&text)?;
            let after = runfile::parse_with(&up.text, registry).map_err(|e| match e.to_string() {
                e if e.contains("no effect") => format!("{e}. Format 2 read such a key without using it; take it out, then upgrade (the file is left as it was)"),
                e => format!("the upgraded text does not read: {e} (please report this)"),
            })?;
            for n in &up.notes {
                eprintln!("{}: note: {n}", f.display());
            }
            if up.notes.is_empty() && after != before {
                return Err("the upgraded text reads as another run (please report this); the file is left as it was".into());
            }
            if stdout {
                print!("{}", up.text);
                Ok("format 3 printed".into())
            } else {
                std::fs::write(f, &up.text).map_err(|e| e.to_string())?;
                Ok(if after == before { "upgraded to format 3 (the same run)".into() } else { "upgraded to format 3, with the notes above".into() })
            }
        })();
        match r {
            Ok(m) => eprintln!("{}: {m}", f.display()),
            Err(e) => {
                eprintln!("{}: {e}", f.display());
                failed = true;
            }
        }
    }
    if failed { ExitCode::FAILURE } else { ExitCode::SUCCESS }
}

/// The extensions `roemer` itself is built with: one per enabled cargo feature.
pub fn builtin_extensions() -> Vec<&'static dyn Extension> {
    #[allow(unused_mut)]
    let mut p: Vec<&'static dyn Extension> = Vec::new();
    p
}

/// What `roemer extensions` prints: each extension's line, its pieces of format-2 run files (initial-data kinds,
/// tables, observers, with their keys) and whether it reads run files of its own.
pub fn extensions_listing(extensions: &[&dyn Extension], registry: &Registry) -> String {
    let mut s = String::new();
    if extensions.is_empty() {
        s += "no extensions (they are compiled in, as cargo features)\n";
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
    let Some(cmd) = args.first() else { return usage() };
    if cmd == "--version" || cmd == "-V" {
        println!("roemer {} (git commit {GIT_COMMIT})", env!("CARGO_PKG_VERSION"));
        return ExitCode::SUCCESS;
    }
    if cmd != "cluster" && args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    if cmd == "cluster" {
        #[cfg(feature = "cluster")]
        return numerical_relativity_cluster::main_with(args[1..].to_vec());
        #[cfg(not(feature = "cluster"))]
        {
            eprintln!("roemer cluster: this roemer is built without the `cluster` feature (on by default: cargo install roemer)");
            return ExitCode::from(2);
        }
    }
    // the pieces of format-2 run files: the built-in ones and the extensions' (a name registered twice stops here)
    let registry = match Registry::with(extensions) {
        Ok(r) => std::sync::Arc::new(r),
        Err(e) => {
            eprintln!("roemer: {e}");
            return ExitCode::from(2);
        }
    };
    if cmd == "extensions" {
        print!("{}", extensions_listing(extensions, &registry));
        return ExitCode::SUCCESS;
    }
    if cmd == "testbed" {
        return testbed(&args[1..]);
    }
    if cmd == "lorene-points" || cmd == "fuka-points" {
        return match lorene_points(&args[1..], cmd == "fuka-points") {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("roemer {cmd}: {e}");
                ExitCode::FAILURE
            }
        };
    }
    if cmd == "upgrade" {
        let stdout = args[1..].iter().any(|a| a == "--stdout");
        let files: Vec<PathBuf> = args[1..].iter().filter(|a| *a != "--stdout").map(PathBuf::from).collect();
        if files.is_empty() {
            return usage();
        }
        return upgrade(&files, stdout, &registry);
    }
    if cmd == "assist" {
        return match assist(&args[1..]) {
            Ok(true) => ExitCode::SUCCESS,
            Ok(false) => usage(),
            Err(e) => {
                eprintln!("roemer assist: {e}");
                ExitCode::FAILURE
            }
        };
    }
    if cmd == "waves" {
        return match waves(&args[1..]) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("roemer waves: {e}");
                ExitCode::FAILURE
            }
        };
    }
    if cmd == "cce" {
        return match numerical_relativity::cce::cli::run(&args[1..]) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                eprintln!("roemer cce: {e}");
                ExitCode::FAILURE
            }
        };
    }
    let mut out = PathBuf::from("results");
    let mut files = Vec::new();
    let mut ahead = Ahead::Auto;
    let mut from: Option<PathBuf> = None;
    let (mut gpus, mut computers): (Option<Cards>, Option<Cards>) = (None, None);
    let mut measure: Option<PathBuf> = None;
    let (mut rerun, mut data) = (false, false);
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        if a == "--rerun" && cmd == "run" {
            rerun = true;
        } else if a == "--data" && cmd == "check" {
            data = true;
        } else if a == "--gpus" && (cmd == "run" || cmd == "check") {
            let Some(v) = it.next() else { return usage() };
            if let Err(e) = gpus.insert(Cards::default()).set_from_argument(v) {
                eprintln!("{e}");
                return ExitCode::FAILURE;
            }
        } else if a == "--measure" && cmd == "check" {
            match it.next() {
                Some(f) => measure = Some(PathBuf::from(f)),
                None => return usage(),
            }
        } else if a == "--computers" && (cmd == "run" || cmd == "check") {
            let Some(v) = it.next() else { return usage() };
            if let Err(e) = computers.insert(Cards::default()).set_computers_from_argument(v) {
                eprintln!("{e}");
                return ExitCode::FAILURE;
            }
        } else if a == "--from" && cmd == "run" {
            match it.next() {
                Some(c) => from = Some(PathBuf::from(c)),
                None => return usage(),
            }
        } else if a == "--out" {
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
    if let Some(to) = &measure {
        if let Err(e) = write_numbers(to, gpus.clone().unwrap_or(Cards { which: numerical_relativity::run::cards::Which::All, ..Cards::default() })) {
            eprintln!("--measure: {e}");
            return ExitCode::FAILURE;
        }
        if files.is_empty() {
            return ExitCode::SUCCESS;
        }
    }
    if files.is_empty() {
        return usage();
    }
    if from.is_some() && files.len() != 1 {
        eprintln!("roemer run --from CHECKPOINT: give exactly one run file (the branch)");
        return ExitCode::FAILURE;
    }
    if cmd == "run"
        && let Err(e) = outputs::distinct(&files, &out)
    {
        eprintln!("{e}");
        return ExitCode::FAILURE;
    }
    // parse everything first: a bad file is found before hours of computing (review C5)
    let mut specs: Vec<(PathBuf, String, &dyn Extension)> = Vec::new();
    let mut specs2: Vec<(PathBuf, String, numerical_relativity::run::runfile::RunFile)> = Vec::new();
    let mut specs_gh: Vec<(PathBuf, String)> = Vec::new();
    let mut bad = Vec::new();
    for f in &files {
        // format 2 (any evolution) is read by the package; other formats by the first extension that claims them
        let text = match std::fs::read_to_string(f) {
            Ok(t) => t,
            Err(e) => {
                bad.push(format!("{}: {e}", f.display()));
                continue;
            }
        };
        if numerical_relativity::spacetime::gh::runfile::is_gh(&text) {
            // the GH formulation (0.11) has run files of its own
            match numerical_relativity::spacetime::gh::runfile::parse(&text).and_then(|_| one_card(&[&gpus, &computers], "generalized harmonic runs")) {
                Ok(_) => specs_gh.push((f.clone(), text)),
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else if numerical_relativity::spacetime::sgb::runfile::is_sgb(&text) {
            match numerical_relativity::spacetime::sgb::runfile::parse(&text).and_then(|_| one_card(&[&gpus, &computers], "scalar–Gauss–Bonnet runs")) {
                Ok(_) => specs_gh.push((f.clone(), text)),
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else if numerical_relativity::run::runfile::is_run_file(&text) {
            match numerical_relativity::run::runfile::parse_with(&text, &registry).map_err(|e| e.to_string()).and_then(|rf| with_cards(rf, &gpus, &computers)) {
                Ok(mut rf) => {
                    // (what has just been measured, unless the file gives numbers of its own)
                    if let Some(to) = &measure {
                        rf.evolution.cards.machine.get_or_insert(numerical_relativity::run::machine::Given::File(to.display().to_string()));
                    }
                    for n in numerical_relativity::run::runfile::notes(&text) {
                        eprintln!("{}: note: {n}", f.display());
                    }
                    specs2.push((f.clone(), text, rf))
                }
                Err(e) => bad.push(format!("{}: {e}", f.display())),
            }
        } else if let Some(p) = match numerical_relativity::run::extension::claimant(extensions, &text) {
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
            bad.push(format!(
                "{}: not a run file of format 3 or 2 (`format = 3`), and no extension reads it{}",
                f.display(),
                if !text.lines().any(|l| l.trim_start().starts_with("format")) {
                    ". A file without `format = …` is not a run file of this program"
                } else if extensions.is_empty() {
                    ". Run files of format 1 are not read"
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
            let available = available_memory_gb();
            let gpu_here = if specs2.iter().any(|(_, _, rf)| rf.evolution.device == "gpu") { Some(gpu_usable()) } else { None };
            for (f, text, rf) in &specs2 {
                let name = name_of(f);
                println!("{name}: format {}: {}", numerical_relativity::run::runfile::format_of(text).unwrap_or(3), registry.describe(rf));
                rf.warnings().iter().for_each(|w| println!("{name}: {w}"));
                // the layout is allocated (not filled) to be checked, the initial data only with --data: a file meant
                // for a larger machine can be checked here
                let need = registry.memory_estimate_gb(rf);
                let fits = available.is_none_or(|a| need <= a);
                if let (false, Some(a)) = (fits, available) {
                    println!("{name}: warning: the run needs about {need:.1} GB, this machine has {a:.1} GB available: checked without laying out its boxes{}", if data { " (and without its initial data)" } else { "" });
                }
                if rf.evolution.device == "gpu" && gpu_here == Some(false) {
                    println!("{name}: warning: {NO_GPU}; roemer run stops on this file here");
                }
                if !rf.evolution.cards.first_card_only() {
                    match numerical_relativity_gpu::multi::run::check(rf, &registry) {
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
                    (true, true) => registry.check_layout(rf).and_then(|_| registry.build(rf).map(|_| ())),
                };
                if let Err(e) = r {
                    bad.push(format!("{name}: {e}"));
                    eprintln!("{}", bad.last().unwrap());
                }
            }
            for (f, text) in &specs_gh {
                let kind = if numerical_relativity::spacetime::sgb::runfile::is_sgb(text) { "scalar–Gauss–Bonnet" } else { "generalized harmonic" };
                println!("{}: format 3: {kind} run file", name_of(f));
                let mut end = None;
                if let Ok(rf) = numerical_relativity::spacetime::gh::runfile::parse(text) {
                    rf.warnings().iter().for_each(|w| println!("{}: {w}", name_of(f)));
                    end = rf.ends_beside();
                } else if let Ok(rf) = numerical_relativity::spacetime::sgb::runfile::parse(text) {
                    end = rf.ends_beside();
                }
                end.iter().for_each(|e| println!("{}: the run ends at t = {e}", name_of(f)));
            }
            for (f, text, p) in &specs {
                // checked while reading; print the extension's description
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
            if from.is_some() && specs2.is_empty() {
                eprintln!("roemer run --from: branching needs a run file of format 3 or 2");
                return ExitCode::FAILURE;
            }
            let mut failed = Vec::new();
            for (f, text) in &specs_gh {
                let name = name_of(f);
                let say = |l: &str| println!("{l}");
                let done = if numerical_relativity::spacetime::sgb::runfile::is_sgb(text) { run_sgb(text, &name, &out, say) } else { run_gh(text, &name, &out, say) };
                if let Err(e) = done {
                    println!("== {name} failed: {e}");
                    failed.push(name);
                }
            }
            for (f, text, rf) in &specs2 {
                let name = name_of(f);
                if let Some(why) = skip_reason(&out, &name, text, rerun, from.is_some(), &registry) {
                    println!("== {name}: {why}");
                    continue;
                }
                if rerun && from.is_none() {
                    drop_kept_checkpoint(&out, &name);
                }
                // a completed run that kept its checkpoint here: the branch would resume that one instead
                if from.is_some() && completed(&out, &name) && out.join(format!("checkpoints/{name}.ckpt")).exists() {
                    println!("== {name} failed: {} completed and kept its checkpoint; continue it into another --out folder or under another file name (the branch writes an output of its own)", out.join(format!("{name}.h5")).display());
                    failed.push(name);
                    continue;
                }
                if let Err(e) = run_format_2_with(rf, text, &name, &out, from.as_deref(), Some(registry.clone()), |l| println!("{l}")) {
                    println!("== {name} failed: {e}");
                    failed.push(name);
                }
            }
            // extension run files; while one evolves on the GPU, the next one's initial data are prepared on the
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

/// `roemer lorene-points FILE.toml [--out POINTS]`: the points at which `lorene-export` evaluates a LORENE data set
/// for this run file; `roemer fuka-points` (`fuka`): those at which `fuka-export` evaluates a FUKA data
/// set (the same points, in km with the IAU's G M_sun).
fn lorene_points(args: &[String], fuka: bool) -> Result<(), String> {
    let (cmd, kind) = if fuka { ("fuka-points", "fuka") } else { ("lorene-points", "lorene") };
    let (mut file, mut out) = (None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--out" => out = Some(PathBuf::from(it.next().ok_or("--out needs a file name")?)),
            f if file.is_none() => file = Some(PathBuf::from(f)),
            f => return Err(format!("unexpected argument '{f}' (usage: roemer {cmd} FILE.toml [--out POINTS])")),
        }
    }
    let file = file.ok_or(format!("usage: roemer {cmd} FILE.toml [--out POINTS]"))?;
    let text = std::fs::read_to_string(&file).map_err(|e| format!("{}: {e}", file.display()))?;
    let rf = numerical_relativity::run::runfile::parse(&text).map_err(|e| format!("{}: {e}", file.display()))?;
    let Some(spec) = rf.initial_data.imported() else {
        return Err(format!("{}: [initial_data] kind is not \"{kind}\"", file.display()));
    };
    if spec.kind() != kind {
        return Err(format!("{}: [initial_data] kind = \"{}\": use roemer {}-points", file.display(), spec.kind(), spec.kind()));
    }
    let out = out.unwrap_or_else(|| Path::new(&spec.file).with_extension("points"));
    let pts = numerical_relativity::initial_data::lorene::points_of(&rf)?;
    if fuka {
        numerical_relativity::initial_data::lorene::write_points_in(&out, &pts, numerical_relativity::initial_data::fuka::km_per_unit())?;
    } else {
        numerical_relativity::initial_data::lorene::write_points(&out, &pts)?;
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
    use numerical_relativity::spacetime::chi_floor::{FloorRecord, CHI_FLOOR_ATTR};
    use numerical_relativity::spacetime::testbeds::{run_with, Testbed, TestbedGauge, TestbedRow, TestbedRun};
    use std::io::Write;
    let Some(test) = args.first().and_then(|a| Testbed::parse(a)) else {
        eprintln!("unknown testbed; use robust-stability, linear-wave, gauge-wave-A, shifted-gauge-wave-A (e.g. 0.01), gowdy-expanding or gowdy-collapsing");
        return usage();
    };
    let (mut rhos, mut t_end, mut every, mut eps_ko, mut kappa1, mut out) = (vec![1usize, 2, 4], 1000.0, 10.0, 0.0, 0.0, PathBuf::from("results"));
    let mut divide_by_lapse = false;
    let mut gauge = TestbedGauge::Specified;
    let mut formulation = numerical_relativity::spacetime::z4c::Formulation::Z4c;
    let mut impose = false;
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        let Some(v) = it.next() else { return usage() };
        let ok = match a.as_str() {
            "--rho" => v.split(',').map(|r| r.trim().parse::<usize>()).collect::<Result<Vec<_>, _>>().map(|r| rhos = r).is_ok(),
            "--t-end" => v.parse().map(|x| t_end = x).is_ok(),
            "--every" => v.parse().map(|x| every = x).is_ok(),
            "--ko" => v.parse().map(|x| eps_ko = x).is_ok(),
            "--kappa1" => v.parse().map(|x| kappa1 = x).is_ok(),
            "--divide-by-lapse" => v.parse().map(|x| divide_by_lapse = x).is_ok(),
            "--gauge" => TestbedGauge::parse(v).map(|g| gauge = g).is_some(),
            "--scheme" => numerical_relativity::spacetime::z4c::Formulation::parse(v).map(|f| formulation = f).is_some(),
            "--impose-algebraic-constraints" => v.parse().map(|x| impose = x).is_ok(),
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
        // the formulation appears in the name only when it is not the default, so Z4c names are unchanged
        let sname = if formulation == numerical_relativity::spacetime::z4c::Formulation::Z4c { String::new() } else { format!("_{}", formulation.name()) };
        let iname = if impose { "_imposed" } else { "" };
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
        let _ = writeln!(f, "{}", TestbedRow::HEADER);
        let start = std::time::Instant::now();
        let mut warned = false;
        let mut floor: Option<FloorRecord> = None;
        let res = run_with(&r, |p| p.with_impose_algebraic_constraints(impose), |row| {
            if !warned && let Some(w) = r.damping_load(row.alpha_max).and_then(|l| l.warning()) {
                println!("{name}: t = {}: {w}", row.t);
                warned = true;
            }
            if floor.is_none() && let Some(w) = row.chi_floor.warning() {
                println!("{name}: t = {}: {w}", row.t);
            }
            floor = FloorRecord::with(floor, row.t, &row.chi_floor);
            let _ = writeln!(f, "{}", row.csv());
            let _ = f.flush();
            println!("{name}: t = {:>7.1}  H∞ {:.3e}  H2 {:.3e}  error {:.3e}  α ∈ [{:.6}, {:.6}]", row.t, row.hamiltonian_linf, row.hamiltonian_l2, row.error, row.alpha_min, row.alpha_max);
        });
        drop(f);
        let end = match res {
            Ok(()) => format!("completed to t = {t_end}"),
            Err(e) => {
                status = ExitCode::FAILURE;
                format!("ended at {e}")
            }
        };
        let secs = start.elapsed().as_secs_f64();
        println!("== {name}: {end} in {secs:.0} s");
        let _ = std::fs::rename(&partial, out.join(format!("{name}.csv")));
        let prov = format!(
            "roemer {} (git {})\ntestbed {}\nrho {rho} (nx = {}, dx = 1/{}), dt = {} dx, ko {eps_ko}, kappa1 {kappa1}{}, gauge {}, scheme {formulation:?}{}\nt_end {t_end}, output every {every}\n{}result: {end}, {secs:.0} s\n",
            env!("CARGO_PKG_VERSION"), GIT_COMMIT, test.name(), 50 * rho, 50 * rho, test.courant(), if divide_by_lapse { " / lapse" } else { "" }, gauge.name(), if impose { ", algebraic constraints imposed after every step" } else { "" },
            floor.map_or(String::new(), |f| format!("{CHI_FLOOR_ATTR}: {}\n", f.text()))
        );
        let _ = std::fs::write(out.join(format!("{name}.provenance.txt")), prov);
    }
    status
}

/// `roemer waves`: post-process the Ψ₄ modes of a `waves` observer (see `numerical_relativity::analysis::waveforms::analyse`).
fn waves(args: &[String]) -> Result<(), String> {
    let mut file = None;
    let (mut mass, mut series, mut order, mut omega0, mut out) = (None, "waves".to_string(), 2usize, None, None);
    let mut formula = false;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{a} needs a value"));
        match a.as_str() {
            "--mass" => mass = Some(val()?.parse::<f64>().map_err(|e| e.to_string())?),
            "--series" => series = val()?,
            "--order" => order = val()?.parse().map_err(|e: std::num::ParseIntError| e.to_string())?,
            "--omega0" => omega0 = Some(val()?.parse::<f64>().map_err(|e| e.to_string())?),
            "--method" => {
                formula = match val()?.as_str() {
                    "formula" => true,
                    "polynomial" => false,
                    m => return Err(format!("--method {m}: polynomial or formula")),
                }
            }
            "--out" => out = Some(val()?),
            f if file.is_none() => file = Some(f.to_string()),
            f => return Err(format!("unexpected argument {f}")),
        }
    }
    let file = file.ok_or("usage: roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv]")?;
    let mass = mass.ok_or("--mass M (the total mass, for the areal radius and the retarded time) is required")?;
    let o = numerical_relativity::run::output::RunOutput::read(Path::new(&file))?;
    let s = o.series(&series).ok_or(format!("{file}: no series '{series}'"))?;
    let vectors = numerical_relativity::analysis::psi4::Psi4Vectors::of(&o).map_err(|e| format!("{file}: {e}"))?;
    let w = numerical_relativity::analysis::waveforms::analyse(s, vectors, mass, order, omega0)?;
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
        if vectors == numerical_relativity::analysis::psi4::Psi4Vectors::Orthonormal { "" } else { " (Ψ₄ taken with flat vectors is divided by (1 + M/2r)⁴ here)" }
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
        None => println!("  (extrapolation needs more than {order} radii)"),
    }
    for n in &w.notes {
        println!("  note: {n}");
    }
    if let Some(path) = out {
        let (u, psi4, strain) = match &w.extrapolated {
            _ if formula => (&one.u, &one.psi4, &one.strain),
            Some(x) => (&x.u, &x.psi4, &x.strain),
            None => return Err(format!("--out: the polynomial of order {order} needs more than {order} radii; --method formula needs one")),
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

    /// N-e of `plan_multi_gpu.md`: `roemer assist` without `--from`, with addresses that mean everybody, or misspelt.
    #[test]
    fn assist_says_what_it_needs() {
        let with = |a: &str| assist(&a.split_whitespace().map(str::to_string).collect::<Vec<_>>());
        assert!(with("--listen 127.0.0.1:0").unwrap_err().contains("--listen needs --from"));
        assert_eq!((with("--from 127.0.0.1"), with("--listen"), with("--often")), (Ok(false), Ok(false), Ok(false)));
        for (args, says) in [("--listen 0.0.0.0:0 --from 127.0.0.1", "every address"), ("--listen 127.0.0.1:0 --from 0.0.0.0", "every computer"), ("--listen 127.0.0.1:0 --from me", "--from me")] {
            let e = with(args).unwrap_err();
            assert!(e.contains(says) || e.contains("this machine has 0 cards"), "{args}: {e}");
        }
    }

    /// `--gpus` replaces the file's `[device] gpus` (not its `block_points`) for a run on the GPU that can use them, and is refused by name
    /// for every other kind.
    #[test]
    fn gpus_on_the_command_line() {
        use numerical_relativity::run::{cards::Which, runfile::parse};
        let gpus = |v: &str| {
            let mut c = Cards::default();
            c.set_from_argument(v).unwrap();
            Some(c)
        };
        let hole = "format = 3\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.25, 0.25, 0.25]\n[evolution]\nt_end = 1.0\n[device]\nkind = \"gpu\"\ngpus = 2\nblock_points = 16\n";
        let cards = |given| with_cards(parse(hole).unwrap(), &given, &None).unwrap().evolution.cards;
        assert_eq!(cards(None).which, Which::Count(2));
        assert_eq!(cards(gpus("all")), Cards { which: Which::All, block_points: Some(16), ..Cards::default() });
        let universe = "format = 3\n[grid]\npoints = 32\nspacing = 0.2\nboundary = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[evolution]\nt_end = 6.0\n[device]\nkind = \"gpu\"\n";
        assert_eq!(with_cards(parse(universe).unwrap(), &gpus("2"), &None).unwrap().evolution.cards.which, Which::Count(2));
        let cpu = parse(&hole.replace("kind = \"gpu\"\ngpus = 2\nblock_points = 16\n", "kind = \"cpu\"\n")).unwrap();
        assert!(with_cards(cpu.clone(), &gpus("2"), &None).unwrap_err().contains("--gpus needs [device] kind = \"gpu\""));
        let star = parse("format = 3\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n[device]\nkind = \"gpu\"\n").unwrap();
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
        assert_eq!(with_cards(parse(hole).unwrap(), &None, &other).unwrap().evolution.cards.computers, ["10.0.0.2:4040"]);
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
        let mut o = numerical_relativity::run::output::RunOutput::new();
        o.set_attr("result", "stopped at step 3");
        o.write(&dir.join("a.h5")).unwrap();
        drop_kept_checkpoint(&dir, "a");
        assert!(ck.exists(), "an interrupted run keeps its checkpoint");
        o.set_attr("result", "completed to t = 1");
        o.write(&dir.join("a.h5")).unwrap();
        assert!(completed(&dir, "a"));
        drop_kept_checkpoint(&dir, "a");
        assert!(!ck.exists(), "a completed run's kept checkpoint is removed");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A finished run with the same run file is skipped; not with --rerun, not when branching (--from), not when the
    /// run file changed, not when the output says it failed.
    #[test]
    fn finished_runs_are_skipped_unless_asked_otherwise() {
        let dir = std::env::temp_dir().join(format!("roemer_skip_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = "format = 3\n# a run file\n";
        let reg = Registry::builtin();
        let mut o = numerical_relativity::run::output::RunOutput::new();
        o.set_attr("run_file", text);
        o.set_attr("result", "completed to t = 1");
        o.write(&dir.join("a.h5")).unwrap();
        assert!(skip_reason(&dir, "a", text, false, false, reg).unwrap().contains("skipped (roemer run --rerun computes it again)"));
        assert!(skip_reason(&dir, "a", text, true, false, reg).is_none());
        assert!(skip_reason(&dir, "a", text, false, true, reg).is_none(), "--from starts a new branch");
        assert!(skip_reason(&dir, "a", "format = 3\n", false, false, reg).is_none());
        assert!(skip_reason(&dir, "b", text, false, false, reg).is_none());
        // a format-2 run file and its upgrade are the same run (the output of 0.9 holds the format-2 text)
        let v2 = "format = 2\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\nkappa1 = 0.1\n[evolution]\nt_end = 1.0\n";
        let v3 = numerical_relativity::run::runfile::upgrade::upgrade_2_to_3(v2).unwrap().text;
        o.set_attr("run_file", v2);
        o.write(&dir.join("a.h5")).unwrap();
        assert!(skip_reason(&dir, "a", &v3, false, false, reg).is_some());
        assert!(skip_reason(&dir, "a", &v3.replace("kappa1 = 0.1", "kappa1 = 0.2"), false, false, reg).is_none());
        // so are a format-3 file with a key under its former name and that file rewritten by `roemer upgrade`
        let old = v3.clone() + "[device]\nkind = \"cpu\"\nout_of_core = false   # one card\n";
        o.set_attr("run_file", &old);
        o.write(&dir.join("a.h5")).unwrap();
        let file = dir.join("old.toml");
        std::fs::write(&file, &old).unwrap();
        for _ in 0..2 {
            assert_eq!(upgrade(std::slice::from_ref(&file), false, reg), ExitCode::SUCCESS);
            let new = std::fs::read_to_string(&file).unwrap();
            assert_eq!(new, old.replace("out_of_core", "ram_expansion"));
            assert!(skip_reason(&dir, "a", &new, false, false, reg).is_some());
        }
        o.set_attr("result", "failed at t = 0.5: x");
        o.write(&dir.join("a.h5")).unwrap();
        assert!(skip_reason(&dir, "a", &v3, false, false, reg).is_none());
        std::fs::remove_dir_all(&dir).ok();
    }
}
