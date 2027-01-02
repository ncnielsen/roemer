//! Part D of `verification/harmonic-edge`: the spinning hole of `new_checks_spin spin` (GPU crate) with a choice of outer edge and time
//! step, on the processor. Prints numbers; judges nothing (that is `verification/new-checks-0.16c/judge.py`).
//!
//!     harmonic_edge_spin POINTS SPACING T_END EVERY EDGE STEP OUT.csv [MINUTES]
//!
//! EDGE: `fixed` or `constraint_preserving`. STEP: the time step as a fraction of each box's spacing. A row every EVERY of time.
//! OUT.csv appears when the run has ended; until then its rows are in OUT.csv.part. Every MINUTES (15) of wall clock the state is saved in
//! OUT.csv.state, from which the same call goes on, with the same numbers to the last bit. What a run file with this edge refuses is
//! refused here: at the start nothing is written; during the run the output ends with a line `# …`, as for a state that is not finite.
//! Columns: those of `new_checks_spin`, then the largest shift at the edge over the speed of light and the seconds used so far.
use roemer_core::run::checkpoint::{self, sha256, Checkpoint, Section};
use roemer_core::run::clock::Clock;
use roemer_core::run::system::{Restore, System};
use roemer_core::run::Env;
use roemer_core::spacetime::gh::grid::GhBoundary;
use roemer_core::spacetime::gh::run::{build, GhSystem};
use roemer_core::spacetime::gh::runfile::{self, GhRunFile};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

#[path = "spinning_hole/hole.rs"]
mod hole;
use hole::{agrees_with_the_run_file, boxes, params, row, steps, Kerr, COLUMNS, CUT_OUT, DISSIPATION, LEVELS, SPIN};

/// The sections of a saved state that are not the boxes'.
const ROWS: &str = "rows";
const PLACE: &str = "place";

/// The run file of the same boxes and settings, with a spin of the same size along z: it holds the limits of the edge.
fn run_file(n: usize, coarse: f64, t_end: f64, edge: &str, step: f64) -> Result<GhRunFile, String> {
    let spin = SPIN.iter().map(|a| a * a).sum::<f64>().sqrt();
    let rf = runfile::parse(&format!(
        "format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = {coarse}\npoints = {n}\nlevels = {LEVELS}\n[boundary]\nkind = \"{edge}\"\n\
         [initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nkerr_a = {spin}\nposition = [0.0, 0.0, 0.0]\n\
         [evolution]\nformulation = \"gh\"\nt_end = {t_end:?}\ncourant = {step}\ndissipation = {DISSIPATION}\n[evolution.damping]\ngamma0 = {:?}\n\
         [[excision]]\nbody = 1\nradius = {CUT_OUT}\n",
        params().gamma0
    ))?;
    assert!(rf.shift_term && rf.excision.as_ref().is_some_and(|e| e.copy), "the run file has other settings than the hole");
    Ok(rf)
}

/// A row with the two columns of this program.
fn full_row(sys: &GhSystem, exact: &Kerr, t: f64, horizon: bool, seconds: f64) -> String {
    format!("{},{:.6},{seconds:.1}\n", row(&sys.tree, exact, &sys.params, t, horizon), sys.tree.levels[0][0].grid.edge_shift())
}

struct Files {
    out: PathBuf,
    part: PathBuf,
    state: PathBuf,
}

impl Files {
    fn of(out: &str) -> Self {
        let with = |end: &str| PathBuf::from(format!("{out}{end}"));
        Self { out: with(""), part: with(".part"), state: with(".state") }
    }
    /// The rows so far, whole.
    fn rows(&self, rows: &str) -> std::io::Result<()> {
        std::fs::File::create(&self.part)?.write_all(rows.as_bytes())
    }
    /// One more.
    fn add(&self, line: &str) -> std::io::Result<()> {
        std::fs::OpenOptions::new().append(true).open(&self.part)?.write_all(line.as_bytes())
    }
}

/// The state after `s` steps with the rows so far. Written beside the old one and then renamed; the one before stays as `.prev`.
fn save(sys: &mut GhSystem, call: &str, s: usize, seconds: f64, rows: &str, path: &Path) -> roemer_core::Result<()> {
    let mut sections = sys.save()?;
    sections.push(Section::f64(PLACE, 1, vec![s as f64, seconds]));
    sections.push(Section::bytes(ROWS, 1, rows.as_bytes().to_vec()));
    let mut header = toml::Table::new();
    header.insert("call".into(), toml::Value::String(call.into()));
    Ok(checkpoint::save(&Checkpoint { header, sections }, path)?)
}

/// (steps done, seconds used, rows so far) of a saved state, taken over by `sys`; `None` without one.
fn go_on(sys: &mut GhSystem, call: &str, path: &Path) -> Result<Option<(usize, f64, String)>, String> {
    let Some((ck, _)) = checkpoint::load(path, &|_| true, &mut |line| println!("{line}")).map_err(|e| e.to_string())? else { return Ok(None) };
    if ck.header.get("call").and_then(|c| c.as_str()) != Some(call) {
        return Err(format!("{} is the saved state of another run: {:?}, not {call:?}", path.display(), ck.header.get("call")));
    }
    sys.restore(&ck, Restore::Resume).map_err(|e| e.to_string())?;
    let place = ck.section(PLACE).and_then(|p| p.as_f64()).ok_or("the saved state has no place")?;
    let rows = ck.section(ROWS).and_then(|r| r.as_bytes()).ok_or("the saved state has no rows")?;
    Ok(Some((place[0] as usize, place[1], String::from_utf8(rows.to_vec()).map_err(|e| e.to_string())?)))
}

fn run(a: &[String]) -> Result<(), String> {
    agrees_with_the_run_file();
    let number = |i: usize| a[i].parse::<f64>().map_err(|e| format!("{}: {e}", a[i]));
    let (n, h, t_end, every, edge, step) = (number(0)? as usize, number(1)?, number(2)?, number(3)?, a[4].as_str(), number(5)?);
    let minutes = if a.len() > 7 { number(7)? } else { 15.0 };
    let files = Files::of(&a[6]);
    if files.out.exists() {
        return Err(format!("{} is there already", files.out.display()));
    }
    let io = |e: std::io::Error| format!("{}: {e}", a[6]);
    let coarse = h * (1 << (LEVELS - 1)) as f64;
    let rf = run_file(n, coarse, t_end, edge, step)?;
    // the limit on the shift at the edge at the start, asked of the run file's own boxes; after each step the system asks it of the run's
    build(&rf)?;
    let exact = Kerr { a: SPIN };
    let mut tree = boxes(&exact, n, coarse, rf.boundary);
    if rf.boundary == GhBoundary::ConstraintPreserving {
        // (from the exact solution, also when the run goes on from a saved state)
        tree.levels[0][0].grid.hold_edge();
    }
    let (per_row, dt) = steps(every, step, coarse);
    let rows_in_all = (t_end / every).round() as usize;
    let mut sys = GhSystem::new(&rf, tree, None);
    (sys.params, sys.eps_ko, sys.dt) = (params(), DISSIPATION, dt);
    let call = a[..6].join(" ");

    let begun = Instant::now();
    let found = go_on(&mut sys, &call, &files.state)?;
    let (first, before, mut rows) = match found {
        Some(at) => {
            println!("goes on from t = {}", at.0 as f64 * dt);
            at
        }
        None => (0, 0.0, format!("{COLUMNS},edge_shift,seconds\n{}", full_row(&sys, &exact, 0.0, true, begun.elapsed().as_secs_f64()))),
    };
    files.rows(&rows).map_err(io)?;
    let seconds = |begun: &Instant| before + begun.elapsed().as_secs_f64();
    let mut saved = Instant::now();
    for s in first..rows_in_all * per_row {
        let refused = one_step(&mut sys, s, dt).err();
        let (k, whole) = ((s + 1) / per_row, (s + 1) % per_row == 0);
        let t = if whole { k as f64 * every } else { (s + 1) as f64 * dt };
        let ended = match refused {
            _ if (whole || refused.is_some()) && !sys.tree.finite() => Some(format!("# not finite at t = {t}\n")),
            Some(why) => Some(format!("# refused at t = {t}: {}\n", why.replace('\n', " "))),
            None => None,
        };
        let line = match &ended {
            Some(why) => why.clone(),
            None if whole => full_row(&sys, &exact, t, k % 10 == 0 || k == rows_in_all, seconds(&begun)),
            None => String::new(),
        };
        rows += &line;
        files.add(&line).map_err(io)?;
        if ended.is_some() {
            print!("{line}");
            break;
        }
        // (a state that is not finite is not saved: the next row ends the run)
        if saved.elapsed().as_secs_f64() > 60.0 * minutes && sys.tree.finite() {
            save(&mut sys, &call, s + 1, seconds(&begun), &rows, &files.state).map_err(|e| e.to_string())?;
            println!("saved at t = {}", (s + 1) as f64 * dt);
            saved = Instant::now();
        }
    }
    println!("ended after {:.0} s; the state at the end: {}", seconds(&begun), fingerprint(&mut sys)?);
    std::fs::rename(&files.part, &files.out).map_err(io)?;
    checkpoint::remove(&files.state);
    Ok(())
}

/// Step `s` of the run as the run loop takes it, with what the system refuses after it.
fn one_step(sys: &mut GhSystem, s: usize, dt: f64) -> Result<(), String> {
    let mut log = |line: &str| println!("{line}");
    let mut env = Env::new("harmonic_edge_spin", None, Clock { t0: 0.0, dt, first: s, steps: s + 1 }, &mut log);
    sys.step(&mut env).map_err(|f| f.error.to_string())
}

/// The SHA-256 of every number of the state.
fn fingerprint(sys: &mut GhSystem) -> Result<String, String> {
    let mut all = sha256::Sha256::new();
    for section in sys.save()? {
        if let Some(v) = section.as_f64() {
            v.iter().for_each(|x| all.update(&x.to_le_bytes()));
        }
    }
    Ok(sha256::hex(&all.finish()))
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if !(7..=8).contains(&a.len()) {
        eprintln!("see the head of solver/examples/harmonic_edge_spin.rs");
        std::process::exit(2);
    }
    if let Err(why) = run(&a) {
        eprintln!("{why}");
        std::process::exit(2);
    }
}
