//! What a star's step gives and what it costs on the processor: a digest of every value of the boxes after some steps, the seconds of a step
//! and the largest memory. For comparing two versions of the program (`08_documentation/rebuild_step_list_matter.md`), not physics.
//!
//! `cargo run --release -p numerical-relativity --example matter_steps -- values`, `failures` or `-- time CASE STEPS POINTS`

use numerical_relativity::hydro::eos::tabulated::{model::IdealModel, synthetic};
use numerical_relativity::hydro::eos::{Eos, GammaLaw, Tabulated};
use numerical_relativity::hydro::fluid3d::{Fluid3d, FluidZ4c, Tov};
use numerical_relativity::hydro::fluid_options::{FluidOptions, Prolongation};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::hydro::m1::{Initial, M1};
use numerical_relativity::hydro::mhd::{star_potential, MhdParams, OuterPotential};
use numerical_relativity::hydro::neutrinos::{model_beta_ye, model_composition, Leakage};
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::spacetime::cosmology::{cosmo_params, CosmoEvolver, CosmoGauge, FlrwShell};
use numerical_relativity::spacetime::z4c::{Formulation, Z4cParams, Z_ALPHA};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::time::Instant;

/// FNV-1a over the bits of the values.
struct Digest(u64);

impl Digest {
    fn add<'a>(&mut self, v: impl IntoIterator<Item = &'a f64>) {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                self.0 = (self.0 ^ b as u64).wrapping_mul(0x100000001b3);
            }
        }
    }
    fn new() -> Self {
        Self(0xcbf29ce484222325)
    }
}

/// Per box, and then the whole: every array, the counts and the budget.
fn digest(f: &FluidTree) -> String {
    let mut all = Digest::new();
    let mut d = Digest::new();
    let mut n = 0;
    for (l, level) in f.fluids.iter().enumerate() {
        for (i, b) in level.iter().enumerate() {
            let g = &f.tree.levels[l][i].grid;
            d.add(g.raw());
            d.add(f.tree.older(l, i).unwrap_or(&[]));
            d.add(b.u.as_flattened());
            d.add(b.q.as_flattened());
            for v in [&b.mag, &b.dye, &b.ye, &b.temp] {
                d.add(v);
            }
            d.add(b.bc.as_flattened());
            d.add(b.tau.as_flattened());
            d.add(b.rad.as_flattened());
            d.add(b.chi.as_flattened());
            n += g.raw().len() + 10 * b.u.len();
        }
    }
    all.add(&f.m1_left);
    let counts = format!("{:?} {} {} {} {} {:?}", f.budget, f.m1_fallbacks, f.m1_failures, f.covered_resets(), f.strong_field_resets(), f.emitted());
    all.add(&counts.bytes().map(f64::from).collect::<Vec<_>>());
    format!("{n} {:016x} {:016x}", d.0, all.0)
}

fn table() -> Eos {
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 61, 25], 1e-3);
    t.set_composition(model_composition);
    Eos::Tabulated(Tabulated::new(Box::leak(Box::new(t)), 1e-3, -1.0))
}

#[derive(Clone, Copy, Debug)]
struct Physics {
    /// 0: none, 1: leakage, 2: transport.
    neutrinos: usize,
    cowling: bool,
    corrected: bool,
    how: Prolongation,
    field: bool,
    table: bool,
}

type Boxes = Vec<Vec<(usize, f64, [f64; 3])>>;

fn star(boxes: &Boxes, p: Physics, eos: Eos) -> FluidTree {
    let tov = Tov::solve_eos(&eos, 100.0, 1.28e-3);
    let mut tree = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    tree.fill_from_adm(|x| tov.at(x).0);
    let prim = |x: [f64; 3]| {
        let mut q = tov.at(x).1;
        q[4] *= 1.1;
        // (it moves, so that matter crosses the boxes' faces)
        if q[0] > 1e-8 {
            q[1] = 0.1;
        }
        q
    };
    let mut f = FluidTree::new(tree, FluidOptions::new(eos, 1e-10).with_prolongation(p.how), prim, Z4cParams::default(), 0.1, p.cowling).unwrap();
    if p.table {
        f.set_ye_with(|_, rho, lt| model_beta_ye(rho, lt.exp())).unwrap();
    }
    if p.field {
        let pc = tov.at([0.0; 3]).1[4];
        let outer = if p.cowling { OuterPotential::Extrapolate } else { OuterPotential::Gradient };
        let pot = move |x: [f64; 3], pr: f64| {
            let (ax, ay) = star_potential(x, [0.0; 3], pr, 0.04 * pc, 1.0, 4.0);
            [ax, ay, 0.0]
        };
        f.enable_mhd(MhdParams { outer, ..MhdParams::new(1.5 / 0.175) }, pot).unwrap();
    }
    match p.neutrinos {
        1 => _ = f.enable_leakage(Leakage { sweeps: 2, initial_sweeps: 4, ..Leakage::default() }).unwrap(),
        2 => f.enable_m1(M1 { initial: Initial::Equilibrium, ..M1::default() }).unwrap(),
        _ => {}
    }
    f.reflux = p.corrected;
    f
}

const O: [f64; 3] = [0.0; 3];

/// Four levels; two boxes in one parent, and one in the second of them.
fn siblings() -> Boxes {
    vec![vec![(25, 0.7, O)], vec![(33, 0.35, O)], vec![(13, 0.175, [-2.1, 0.0, 0.0]), (17, 0.175, [2.1, 0.0, 0.0])], vec![(13, 0.0875, [2.1, 0.0, 0.0])]]
}

fn one_grid(n: usize, h: f64) -> FluidZ4c {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let mut grid = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    grid.fill_from_adm(|x| tov.at(x).0);
    let fluid = Fluid3d::new(&grid, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1);
    FluidZ4c { grid, fluid, params: Z4cParams::default(), eps_ko: 0.1 }
}

fn universe(shell: bool) -> CosmoEvolver {
    let n = 16;
    let gauge = CosmoGauge { h0: 0.8, mu_l: 4.0 };
    let mut ev = CosmoEvolver::new(n, 1.0 / n as f64, cosmo_params(Formulation::default(), 0.02, 0.0), 0.0, gauge);
    // the background everywhere, then a smooth disturbance of every field
    FlrwShell { layers: n }.impose(ev.grid.raw_mut(), n, &gauge, ev.tau);
    for (k, v) in ev.grid.raw_mut().iter_mut().enumerate() {
        let (p, f) = (k / 26, k % 26);
        let x = [p / (n * n), p / n % n, p % n].map(|i| (std::f64::consts::TAU * i as f64 / n as f64 + f as f64).sin());
        let w = 1e-4 * x[0] * x[1] * x[2];
        *v = if *v == 0.0 { w } else { *v * (1.0 + w) };
    }
    ev.exterior = shell.then_some(FlrwShell::STENCIL);
    ev
}

fn values() {
    let hot = table();
    for neutrinos in 0..3 {
        for bits in 0..16 {
            let p = Physics { neutrinos, cowling: bits & 1 != 0, corrected: bits & 2 != 0, how: if bits & 4 != 0 { Prolongation::Mc } else { Prolongation::Minmod }, field: bits & 8 != 0, table: true };
            let mut f = star(&siblings(), p, hot);
            for _ in 0..2 {
                f.step(0.175).unwrap();
            }
            println!("{p:?}: {}", digest(&f));
        }
    }
    let p = Physics { neutrinos: 0, cowling: false, corrected: true, how: Prolongation::Mc, field: false, table: false };
    for p in [p, Physics { field: true, ..p }, Physics { cowling: true, ..p }] {
        let mut f = star(&siblings(), p, GammaLaw { gamma: 2.0 }.into());
        for _ in 0..3 {
            f.step(0.175).unwrap();
        }
        println!("{p:?}: {}", digest(&f));
    }
    let mut s = one_grid(33, 0.5);
    (0..4).for_each(|_| s.step(0.125).unwrap());
    let mut d = Digest::new();
    d.add(s.grid.raw());
    d.add(s.fluid.u.as_flattened());
    d.add(s.fluid.q.as_flattened());
    (0..4).for_each(|_| s.fluid.step(0.125).unwrap());
    d.add(s.fluid.u.as_flattened());
    d.add(s.fluid.q.as_flattened());
    println!("one grid, with its spacetime and then without: {:016x}", d.0);
    for shell in [false, true] {
        let mut ev = universe(shell);
        (0..5).for_each(|_| ev.step(0.01));
        let mut d = Digest::new();
        d.add(ev.grid.raw());
        d.add([&ev.tau]);
        println!("universe, exterior {shell}: {:016x}", d.0);
    }
}

/// Two boxes that move towards each other and merge.
fn moving() {
    let hot = table();
    let boxes = vec![vec![(25, 0.7, O)], vec![(33, 0.35, O)], vec![(13, 0.175, [-2.1, 0.0, 0.0]), (13, 0.175, [2.1, 0.0, 0.0])]];
    for neutrinos in 0..3 {
        for bits in 0..4 {
            let p = Physics { neutrinos, cowling: bits & 1 != 0, corrected: true, how: Prolongation::Mc, field: bits & 2 != 0, table: true };
            let mut f = star(&boxes, p, hot);
            for n in 0..5 {
                f.step(0.175).unwrap();
                let x = (2.1 - 0.35 * (n + 1) as f64).max(0.35);
                f.follow_to(2, FollowTarget::Punctures(&[[-x, 0.0, 0.0], [x, 0.0, 0.0]])).unwrap();
            }
            f.step(0.175).unwrap();
            println!("moving, {} boxes left, {p:?}: {}", f.fluids[2].len(), digest(&f));
        }
    }
}

/// A lapse that is no number in a finest box: what is told, and what the star is left with.
fn failures() {
    for bits in 0..4 {
        let p = Physics { neutrinos: 0, cowling: false, corrected: true, how: if bits & 1 != 0 { Prolongation::Mc } else { Prolongation::Minmod }, field: bits & 2 != 0, table: false };
        let mut f = star(&siblings(), p, GammaLaw { gamma: 2.0 }.into());
        f.step(0.175).unwrap();
        let grid = &mut f.tree.levels[3][0].grid;
        let (points, fields) = (13usize.pow(3), grid.raw().len() / 13usize.pow(3));
        grid.raw_mut()[points / 2 * fields + Z_ALPHA] = f64::NAN;
        let told = f.step(0.175).err().map_or("no failure".into(), |e| format!("{e}, box {:?}", e.offending_box()));
        println!("{p:?}: {told}: {}", digest(&f));
    }
}

/// The processor time this program has used on all threads (Linux counts it in hundredths of a second).
fn processor_seconds() -> f64 {
    let stat = std::fs::read_to_string("/proc/self/stat").unwrap();
    let after_name = stat.rsplit(')').next().unwrap();
    after_name.split_whitespace().skip(11).take(2).map(|t| t.parse::<f64>().unwrap() / 100.0).sum()
}

fn time(case: &str, steps: usize, n: usize) {
    let h = 14.0 / (n - 1) as f64;
    let boxes = vec![vec![(n, 2.0 * h, O)], vec![(n, h, O)], vec![(n, 0.5 * h, O)]];
    let p = Physics { neutrinos: 0, cowling: false, corrected: true, how: Prolongation::Mc, field: false, table: false };
    let gas: Eos = GammaLaw { gamma: 2.0 }.into();
    let mut run: Box<dyn FnMut()> = match case {
        "grid" => {
            let mut s = one_grid(n, 2.0 * h);
            Box::new(move || s.step(0.5 * h).unwrap())
        }
        _ => {
            let mut f = match case {
                "star" => star(&boxes, p, gas),
                "field" => star(&boxes, Physics { field: true, ..p }, gas),
                "transport" => star(&boxes, Physics { neutrinos: 2, table: true, ..p }, table()),
                _ => panic!("no case {case}"),
            };
            Box::new(move || f.step(0.5 * h).unwrap())
        }
    };
    run();
    let (start, before) = (Instant::now(), processor_seconds());
    (0..steps).for_each(|_| run());
    let [seconds, processor] = [start.elapsed().as_secs_f64(), processor_seconds() - before].map(|s| s / steps as f64);
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let kb = status.lines().find(|l| l.starts_with("VmHWM")).and_then(|l| l.split_whitespace().nth(1)).unwrap_or("0");
    println!("{case} {seconds:.6} {processor:.6} {kb}");
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(String::as_str) {
        Some("time") => time(&a[1], a[2].parse().unwrap(), a[3].parse().unwrap()),
        Some("failures") => failures(),
        Some("moving") => moving(),
        _ => values(),
    }
}
