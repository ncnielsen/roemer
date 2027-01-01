//! One step of Roemer from a given state (../../ONE_STEP.md, part B). It calls functions of roemer-core and holds no equation.
//!
//! ```text
//! one-step rates  STATE OUT RUN.toml [eps=0] [eta=0]   the right-hand sides of every box
//! one-step own1   STATE OUT RUN.toml                   every box after one step of its own, its outer points left as they are
//! one-step own2   STATE OUT RUN.toml                   every box but the coarsest after two, within one step of its parent
//! one-step coarse STATE OUT RUN.toml                   all boxes after one step of the coarsest
//! one-step long   STATE FOLDER RUN.toml STEPS          H after every coarse step; goes on from FOLDER/state.bin if it is there
//! one-step ham    STATE OUT RUN.toml                   H of the state itself
//! one-step normal RUN.toml FOLDER NAME                 the usual run of that file, on the processor
//! ```
//! States are the binary files of `states.py`: "ONESTEP1", then little-endian u64 boxes, fields, step and f64 time; per box u64 points a
//! side, u64 has-earlier, f64 spacing, f64 time step; then per box its values and, if it has them, the earlier ones, \[x\]\[y\]\[z\]\[field\].
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::run::runfile::{self, RunFile};
use roemer_core::spacetime::z4c::{Shift, Z4cParams, Z4C_FIELDS, Z_THETA};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

#[derive(Clone)]
struct Cube {
    n: usize,
    h: f64,
    dt: f64,
    values: Vec<f64>,
    earlier: Option<Vec<f64>>,
}

struct State {
    step: u64,
    time: f64,
    fields: usize,
    boxes: Vec<Cube>,
}

const MAGIC: &[u8; 8] = b"ONESTEP1";

fn numbers(r: &mut impl Read, n: usize) -> Res<Vec<f64>> {
    let mut b = vec![0u8; 8 * n];
    r.read_exact(&mut b)?;
    Ok(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
}

fn read(p: &Path) -> Res<State> {
    let mut r = BufReader::new(std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?);
    let mut m = [0u8; 8];
    r.read_exact(&mut m)?;
    if &m != MAGIC {
        return Err(format!("{}: not a state of states.py", p.display()).into());
    }
    let mut word = [0u8; 8];
    let mut whole = |r: &mut BufReader<std::fs::File>| -> Res<u64> {
        r.read_exact(&mut word)?;
        Ok(u64::from_le_bytes(word))
    };
    let (count, fields, step) = (whole(&mut r)? as usize, whole(&mut r)? as usize, whole(&mut r)?);
    let time = f64::from_bits(whole(&mut r)?);
    let mut heads = Vec::new();
    for _ in 0..count {
        heads.push((whole(&mut r)? as usize, whole(&mut r)? == 1, f64::from_bits(whole(&mut r)?), f64::from_bits(whole(&mut r)?)));
    }
    let mut boxes = Vec::new();
    for (n, has, h, dt) in heads {
        let values = numbers(&mut r, n * n * n * fields)?;
        let earlier = if has { Some(numbers(&mut r, n * n * n * fields)?) } else { None };
        boxes.push(Cube { n, h, dt, values, earlier });
    }
    Ok(State { step, time, fields, boxes })
}

/// Written under another name first, so that a file with the right name is whole.
fn write(p: &Path, s: &State) -> Res<()> {
    let tmp = PathBuf::from(format!("{}.part", p.display()));
    let mut w = BufWriter::new(std::fs::File::create(&tmp)?);
    w.write_all(MAGIC)?;
    for v in [s.boxes.len() as u64, s.fields as u64, s.step, s.time.to_bits()] {
        w.write_all(&v.to_le_bytes())?;
    }
    for b in &s.boxes {
        for v in [b.n as u64, b.earlier.is_some() as u64, b.h.to_bits(), b.dt.to_bits()] {
            w.write_all(&v.to_le_bytes())?;
        }
    }
    for v in s.boxes.iter().flat_map(|b| std::iter::once(&b.values).chain(&b.earlier)).flatten() {
        w.write_all(&v.to_le_bytes())?;
    }
    w.into_inner().map_err(|e| e.to_string())?.sync_all()?;
    Ok(std::fs::rename(tmp, p)?)
}

/// What a run of the run file would use.
struct Settings {
    params: Z4cParams,
    eps: f64,
    edge: Option<f64>,
    join: roemer_core::mesh::join::JoinOrder,
}

fn settings(p: &str) -> Res<Settings> {
    let rf: RunFile = runfile::parse(&std::fs::read_to_string(p)?)?;
    Ok(Settings { params: rf.gauge.params, eps: rf.evolution.dissipation, edge: rf.evolution.radpower(), join: rf.evolution.join_order })
}

fn grid(b: &Cube) -> Z4cGrid {
    let mut g = Z4cGrid::new(b.n, b.h, Z4cBoundary::Sommerfeld);
    g.raw_mut().copy_from_slice(&b.values);
    g
}

/// One box by itself: the coarsest with the outer condition, a finer one with its outer points given.
fn alone(s: &State, k: usize, set: &Settings) -> Z4cGrid {
    let mut g = grid(&s.boxes[k]);
    if k == 0 { g.set_radpower(set.edge) } else { g.set_prescribed_boundary(true) }
    g
}

/// The boxes from `first` inwards as a tree.
fn tree(s: &State, first: usize, set: &Settings) -> Res<RefinedTree> {
    let mut t = RefinedTree::new(s.boxes[first..].iter().map(|b| vec![(grid(b), [0.0; 3])]).collect())?;
    if set.join != t.join_order() {
        t.set_join_order(set.join)?;
    }
    t.levels[0][0].grid.set_radpower(set.edge);
    for l in 1..t.levels.len() {
        t.set_older(l, 0, s.boxes[first + l - 1].earlier.clone());
    }
    t.t = s.time;
    Ok(t)
}

fn like(s: &State, values: Vec<Vec<f64>>, fields: usize, time: f64, step: u64) -> State {
    let boxes = s.boxes.iter().zip(values).map(|(b, values)| Cube { values, earlier: None, ..*b_head(b) }).collect();
    State { step, time, fields, boxes }
}

/// A box without its numbers.
fn b_head(b: &Cube) -> Box<Cube> {
    Box::new(Cube { n: b.n, h: b.h, dt: b.dt, values: Vec::new(), earlier: None })
}

fn hamiltonian<'a>(grids: impl Iterator<Item = &'a Z4cGrid>) -> Vec<Vec<f64>> {
    grids.map(|g| g.constraint_fields(None).0).collect()
}

fn main() -> Res<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let a: Vec<&str> = args.iter().map(String::as_str).collect();
    if let ["normal", run, folder, name] = a[..] {
        let text = std::fs::read_to_string(run)?;
        let rf = runfile::parse_in(&text, Path::new(run).parent().unwrap_or(Path::new("")), roemer_core::run::registry::Registry::builtin())?;
        std::fs::create_dir_all(folder)?;
        return Ok(roemer_core::run::runner::run(&rf, name, Path::new(folder), &[], |l| println!("{l}"))?);
    }
    let [mode, state, out, run, rest @ ..] = &a[..] else { return Err("usage: see the top of main.rs".into()) };
    let (mut set, out) = (settings(run)?, Path::new(out));
    let mut s = read(Path::new(state))?;
    if s.fields != Z4C_FIELDS {
        return Err(format!("{state}: {} fields a point, not {Z4C_FIELDS}", s.fields).into());
    }
    if s.boxes.iter().any(|b| b.values.iter().skip(Z_THETA).step_by(Z4C_FIELDS).any(|v| *v != 0.0)) {
        return Err(format!("{state}: Θ is not zero, which BSSN does not have").into());
    }
    let from = std::time::Instant::now();
    match *mode {
        "rates" => {
            for r in rest {
                match r.split_once('=') {
                    Some(("eps", v)) => set.eps = v.parse()?,
                    Some(("eta", v)) => set.params = set.params.with_shift(Shift::gamma_driver(v.parse()?)),
                    _ => return Err(format!("unknown: {r}").into()),
                }
            }
            let r = (0..s.boxes.len()).map(|k| alone(&s, k, &set).rhs(&set.params, set.eps)).collect();
            write(out, &like(&s, r, Z4C_FIELDS, s.time, s.step))?;
        }
        "own1" => {
            let r = (0..s.boxes.len())
                .map(|k| {
                    let mut g = alone(&s, k, &set);
                    g.step_rk4(s.boxes[k].dt, &set.params, set.eps);
                    g.raw().to_vec()
                })
                .collect();
            write(out, &like(&s, r, Z4C_FIELDS, s.time, s.step))?;
        }
        "own2" => {
            let mut r = vec![vec![f64::NAN; s.boxes[0].values.len()]];
            for k in 1..s.boxes.len() {
                let mut t = tree(&s, k - 1, &set)?;
                t.step(s.boxes[k - 1].dt, &set.params, set.eps);
                r.push(t.levels[1][0].grid.raw().to_vec());
            }
            write(out, &like(&s, r, Z4C_FIELDS, s.time, s.step))?;
        }
        "coarse" => {
            let mut t = tree(&s, 0, &set)?;
            t.step(s.boxes[0].dt, &set.params, set.eps);
            let r = t.levels.iter().map(|l| l[0].grid.raw().to_vec()).collect();
            write(out, &like(&s, r, Z4C_FIELDS, t.t, s.step + 1))?;
        }
        "ham" => {
            let t = tree(&s, 0, &set)?;
            write(out, &like(&s, hamiltonian(t.levels.iter().map(|l| &l[0].grid)), 1, t.t, s.step))?;
        }
        "long" => {
            let steps: u64 = rest.first().ok_or("long: how many steps?")?.parse()?;
            std::fs::create_dir_all(out)?;
            let kept = out.join("state.bin");
            if kept.exists() {
                s = read(&kept)?;
                println!("goes on from step {}", s.step);
            }
            let mut t = tree(&s, 0, &set)?;
            let name = |k: u64| out.join(format!("H_{k:04}.bin"));
            let ham = |t: &RefinedTree, k: u64| write(&name(k), &like(&s, hamiltonian(t.levels.iter().map(|l| &l[0].grid)), 1, t.t, k));
            if !name(s.step).exists() {
                ham(&t, s.step)?;
            }
            for k in s.step + 1..=steps {
                t.step(s.boxes[0].dt, &set.params, set.eps);
                ham(&t, k)?;
                let last = t.levels.len() - 1;
                let boxes = s.boxes.iter().enumerate().map(|(l, b)| Cube { values: t.levels[l][0].grid.raw().to_vec(), earlier: if l < last { t.older(l + 1, 0).map(<[f64]>::to_vec) } else { None }, ..*b_head(b) }).collect();
                write(&kept, &State { step: k, time: t.t, fields: Z4C_FIELDS, boxes })?;
                println!("step {k}, t = {}, {:.0} s", t.t, from.elapsed().as_secs_f64());
            }
        }
        m => return Err(format!("unknown: {m}").into()),
    }
    println!("{mode}: {:.1} s on {} threads", from.elapsed().as_secs_f64(), rayon::current_num_threads());
    Ok(())
}
