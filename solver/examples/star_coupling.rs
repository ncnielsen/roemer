//! How the metric reaches the fluid and the stress-energy goes back: stars, and gas about a black hole, with the two ways of
//! [`Coupling`] (`verification/star-balance/fourth-order-metric/PLAN_0.18.md`).
//!
//!     cargo run --release -p roemer-core --example star_coupling -- force|rates|stress|hole|cost
//!     cargo run --release -p roemer-core --example star_coupling -- run CASE WAY SCHEME H T [AXIS-FILE]
//!     cargo run --release -p roemer-core --example star_coupling -- michel WAY SCHEME H
//!     cargo run --release -p roemer-core --example star_coupling -- puncture WAY H T
//!     cargo run --release -p roemer-core --example star_coupling -- series FILE.h5 NAME    (a series of a run file's output)
//!
//! WAY: mean, fourth_order. SCHEME: mc (HLLE), wenoz (HLLC with the positivity limiter; with a field HLLE). H: the finest spacing.
//! CASE: rest, rate (rest with `outer_edge = "interior-rate"`, the run files' default; the other cases have "sommerfeld"), wide (rest
//! with the outer edge at 44), cut (the edge of the fine box inside the star), moving, one (one box), magnetised (rest with a field
//! inside the star, the largest b²/2p 10⁻³); with "-fixed" the spacetime stays as it is.
use roemer_core::hydro::eos::GammaLaw;
use roemer_core::convergence;
use roemer_core::hydro::fluid3d::{FailedRecovery, Prim5, Tov};
use roemer_core::hydro::fluid_cells::{CellFluid, Coupling, Prolongation};
use roemer_core::hydro::fluid_options::FluidOptions;
use roemer_core::hydro::fluid_scheme::{Reconstruction, Riemann};
use roemer_core::hydro::fluid_tree::stars::MovingStar;
use roemer_core::hydro::fluid_tree::FluidTree;
use roemer_core::hydro::mhd::{star_potential, MhdParams};
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::spacetime::z4c::{det, Z4cParams, Z_ALPHA, Z_CHI};
use roemer_core::spacetime::z4c_grid::{OuterEdge, Z4cBoundary, Z4cGrid};
use rayon::prelude::*;

type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

const WAYS: [Coupling; 2] = [Coupling::Mean, Coupling::FourthOrder];
const SCHEMES: [&str; 2] = ["mc", "wenoz"];
const RHO_C: f64 = 1.28e-3;

fn options(way: Coupling, scheme: &str) -> FluidOptions {
    let o = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_coupling(way).with_prolongation(Prolongation::Mc).with_failed_recovery(FailedRecovery::KeepDensity);
    match scheme {
        "mc" => o,
        "wenoz" => o.with_reconstruction(Reconstruction::WenoZ).with_riemann(Riemann::Hllc).with_positivity(true),
        s => panic!("scheme {s}"),
    }
}

fn norm(x: [f64; 3]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

/// The conserved variables of `q` in the metric of `adm` (D, S_i, τ, times √γ).
fn conserved((g, _, _, _): &Adm, q: &Prim5) -> [f64; 5] {
    let gl = |i: usize, j: usize| g[[[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]];
    let vl: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gl(i, j) * q[1 + j]).sum());
    let w2 = 1.0 / (1.0 - (0..3).map(|i| vl[i] * q[1 + i]).sum::<f64>());
    let (s, d) = (det(g).sqrt(), q[0] * w2.sqrt());
    let e = (q[0] + 2.0 * q[4]) * w2;
    [s * d, s * e * vl[0], s * e * vl[1], s * e * vl[2], s * (e - q[4] - d)]
}

/// √γ ρh W² |∇α| at x: the force that holds up the star.
fn weight(at: &(dyn Fn([f64; 3]) -> (Adm, Prim5) + Sync), x: [f64; 3]) -> f64 {
    let (adm, q) = at(x);
    let u = conserved(&adm, &q);
    let d = 0.02;
    let slope = |a: usize| {
        let f = |s: f64| {
            let mut y = x;
            y[a] += s * d;
            at(y).0 .2
        };
        (f(-2.0) - 8.0 * f(-1.0) + 8.0 * f(1.0) - f(2.0)) / (12.0 * d)
    };
    (u[0] + u[4] + det(&adm.0).sqrt() * q[4]) * norm([slope(0), slope(1), slope(2)])
}

const HS: [f64; 3] = [0.5, 0.25, 0.125];

fn table(name: &str, scheme: &str, rows: &[(Coupling, [f64; 3])]) {
    for (way, e) in rows {
        let r: Vec<String> = (0..3).map(|k| format!("{:.3}", e[k] / rows[0].1[k])).collect();
        println!("{name:22} {scheme:6} {:12} {:.3e} {:.3e} {:.3e}  orders {:.2} {:.2}  / today {}", way.name(), e[0], e[1], e[2], (e[0] / e[1]).log2(), (e[1] / e[2]).log2(), r.join(" "));
    }
}

/// The force left on the exact star at rest.
fn force() {
    let star = Tov::solve(100.0, 2.0, RHO_C);
    let at = |x: [f64; 3]| star.at(x);
    let rms = |r: Vec<Option<f64>>| {
        let (s, n) = r.iter().flatten().fold((0.0, 0.0), |(s, n), v| (s + v, n + 1.0));
        (s / n).sqrt()
    };
    for scheme in SCHEMES {
        let mut boxes = WAYS.map(|w| (w, [0.0; 3]));
        for (l, h) in HS.into_iter().enumerate() {
            let n = 2 * (8.5 / h) as usize + 1;
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| at(x).0);
            for w in 0..2 {
                let mut f = CellFluid::new(&g, [0.0; 3], options(WAYS[w], scheme), |x| at(x).1);
                let u = f.u.clone();
                let (k, _) = f.rhs(&u).unwrap();
                boxes[w].1[l] = rms((0..k.len()).into_par_iter().map(|p| {
                    let x = f.centre_of(p);
                    (0.6..6.5).contains(&norm(x)).then(|| (norm([k[p][1], k[p][2], k[p][3]]) / weight(&at, x)).powi(2))
                }).collect());
            }
        }
        table("force, box", scheme, &boxes);
    }
}

/// S3: a star moving at 0.3 along x; every field moves with it, so ∂ₜu = −v ∂ₓu.
fn rates() {
    let v = 0.3;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, RHO_C), position: [0.0; 3], velocity: [v, 0.0, 0.0] };
    let at = |x: [f64; 3]| star.at(x);
    for scheme in SCHEMES {
        let mut e = [0; 3].map(|_| WAYS.map(|w| (w, [0.0; 3])));
        for (l, h) in HS.into_iter().enumerate() {
            let n = 2 * (8.5 / h) as usize + 1;
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| at(x).0);
            // every cell at 0.5, one of 7 and one of 53 at the finer ones (both odd against the grid: spread evenly)
            let every = [1, 7, 53][l];
            for w in 0..2 {
                let mut f = CellFluid::new(&g, [0.0; 3], options(WAYS[w], scheme), |x| at(x).1);
                let u = f.u.clone();
                let (k, _) = f.rhs(&u).unwrap();
                let terms: Vec<[f64; 6]> = (0..k.len()).into_par_iter().filter(|p| p % every == 0).filter_map(|p| {
                    let x = f.centre_of(p);
                    if !(0.6..6.0).contains(&norm(x)) {
                        return None;
                    }
                    let d = 0.02;
                    let c = [-2.0, -1.0, 1.0, 2.0].map(|s| { let (m, q) = at([x[0] + s * d, x[1], x[2]]); conserved(&m, &q) });
                    let exact: [f64; 5] = std::array::from_fn(|i| -v * (c[0][i] - 8.0 * c[1][i] + 8.0 * c[2][i] - c[3][i]) / (12.0 * d));
                    let o: [f64; 5] = std::array::from_fn(|i| k[p][i] - exact[i]);
                    Some([1.0, o[0].powi(2), exact[0].powi(2), (norm([o[1], o[2], o[3]]) / weight(&at, x)).powi(2), o[4].powi(2), exact[4].powi(2)])
                }).collect();
                let s = terms.iter().fold([0.0; 6], |a, b| std::array::from_fn(|i| a[i] + b[i]));
                e[0][w].1[l] = (s[1] / s[2]).sqrt();
                e[1][w].1[l] = (s[3] / s[0]).sqrt();
                e[2][w].1[l] = (s[4] / s[5]).sqrt();
            }
        }
        for (name, e) in ["moving, rate of D", "moving, rate of S", "moving, rate of tau"].iter().zip(&e) {
            table(name, scheme, e);
        }
    }
}

/// S4 (it does not depend on the scheme).
fn stress() {
    let star = Tov::solve(100.0, 2.0, RHO_C);
    let mut e = [0; 4].map(|_| WAYS.map(|w| (w, [0.0; 3])));
    for (l, h) in HS.into_iter().enumerate() {
        let n = 2 * (10.5 / h) as usize + 1;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| star.at(x).0);
        for w in 0..2 {
            let f = CellFluid::new(&g, [0.0; 3], options(WAYS[w], "mc"), |x| star.at(x).1);
            let t = f.stress_energy_points();
            let mut s = [[0.0f64; 4]; 2];
            for (p, t) in t.iter().enumerate() {
                let x = [p / (n * n), (p / n) % n, p % n].map(|i| (i as f64 - 0.5 * (n - 1) as f64) * h);
                let r = norm(x);
                let k = if r < 6.5 { 0 } else if r < 9.5 { 1 } else { continue };
                let ((g, ..), q) = star.at(x);
                let (d, d3) = (t.rho - q[0] - q[4], t.s_ij[0] - q[4] * g[0]);
                s[k] = [s[k][0] + 1.0, s[k][1] + d * d, s[k][2] + d3 * d3, s[k][3].max(d.abs())];
            }
            e[0][w].1[l] = (s[0][1] / s[0][0]).sqrt() / RHO_C;
            e[1][w].1[l] = (s[0][2] / s[0][0]).sqrt() / RHO_C;
            e[2][w].1[l] = (s[1][1] / s[1][0]).sqrt() / RHO_C;
            e[3][w].1[l] = s[1][3] / RHO_C;
        }
    }
    for (name, e) in ["energy, r < 6.5", "stress xx, r < 6.5", "energy, 6.5 to 9.5", "  the largest there"].iter().zip(&e) {
        table(name, "-", e);
    }
}

/// S5: a hole of mass 1 at rest in isotropic coordinates with the lapse 1/ψ², off the points by 0.3 h.
fn hole() {
    println!("largest relative error of a cell, lapse and sqrt(gamma), today | from the points, by distance from the puncture");
    for h in [1.0 / 16.0, 1.0 / 32.0] {
        let n = (4.0 / h) as usize + 1;
        let exact = |x: [f64; 3]| {
            let psi = 1.0 + 0.5 / norm(x.map(|v| v - 0.3 * h));
            (psi.powi(-2), psi.powi(6))
        };
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| { let (a, s) = exact(x); let g = s.powf(2.0 / 3.0); ([g, 0.0, 0.0, g, 0.0, g], [0.0; 6], a, [0.0; 3]) });
        let bins = [(0.0, 2.0 * h), (2.0 * h, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 1.8)];
        let mut e = [[[0.0f64; 2]; 5]; 2];
        for (w, way) in WAYS.into_iter().enumerate() {
            let f = CellFluid::new(&g, [0.0; 3], options(way, "mc"), |_| [1e-10, 0.0, 0.0, 0.0, 1e-16]);
            for p in 0..f.u.len() {
                let x = f.centre_of(p);
                let r = norm(x.map(|v| v - 0.3 * h));
                if let Some(b) = bins.iter().position(|b| r >= b.0 && r < b.1) {
                    let (a, s) = exact(x);
                    e[w][b][0] = e[w][b][0].max((f.lapse(p) / a - 1.0).abs());
                    e[w][b][1] = e[w][b][1].max((f.sqrt_gamma(p) / s - 1.0).abs());
                }
            }
        }
        for (b, (r0, r1)) in bins.iter().enumerate() {
            println!("h = 1/{:.0}  r = {r0:.4} to {r1:.4}: lapse {:.2e} | {:.2e}, sqrt(gamma) {:.2e} | {:.2e}", 1.0 / h, e[0][b][0], e[1][b][0], e[0][b][1], e[1][b][1]);
        }
    }
}

struct Case {
    boxes: Vec<(usize, f64)>,
    star: MovingStar,
    fixed: bool,
    edge: OuterEdge,
    field: bool,
}

fn case(name: &str, h: f64) -> Case {
    let (kind, fixed) = match name.strip_suffix("-fixed") {
        Some(k) => (k, true),
        None => (name, false),
    };
    // points for a half-width of at least w: 4k + 1
    let points = |w: f64, h: f64| 4 * (0.5 * w / h - 1e-9).ceil() as usize + 1;
    let ghosts = 4.0 * h;
    let boxes;
    let mut star = MovingStar { tov: Tov::solve(100.0, 2.0, RHO_C), position: [0.0; 3], velocity: [0.0; 3] };
    match kind {
        "rest" | "rate" | "magnetised" => boxes = vec![(points(21.0, 2.0 * h), 2.0 * h), (points(8.6 + ghosts, h), h)],
        "wide" => boxes = vec![(points(44.0, 2.0 * h), 2.0 * h), (points(8.6 + ghosts, h), h)],
        "cut" => boxes = vec![(points(21.0, 2.0 * h), 2.0 * h), (points(4.0 + ghosts, h), h)],
        "one" => boxes = vec![(points(if fixed { 12.0 } else { 21.0 }, h), h)],
        "moving" => {
            boxes = vec![(points(23.0, 2.0 * h), 2.0 * h), (points(10.9 + ghosts, h), h)];
            (star.position, star.velocity) = ([-2.25, 0.0, 0.0], [0.3, 0.0, 0.0]);
        }
        k => panic!("case {k}"),
    }
    let edge = if kind == "rate" { OuterEdge::InteriorRate } else { OuterEdge::Sommerfeld };
    Case { boxes, star, fixed, edge, field: kind == "magnetised" }
}

fn way(s: &str) -> Coupling {
    WAYS.into_iter().find(|w| w.name() == s).expect("WAY: mean or fourth_order")
}

fn build(c: &Case, way: Coupling, scheme: &str) -> FluidTree {
    let make = |amplitude: f64| {
        let mut t = RefinedTree::new(c.boxes.iter().map(|&(n, h)| vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect()).unwrap();
        t.levels[0][0].grid.set_radpower(c.edge.radpower());
        t.fill_from_adm(|x| c.star.at(x).0);
        let mut o = options(way, scheme);
        if c.field {
            o = o.with_riemann(Riemann::Hlle);
        }
        let mut f = FluidTree::new(t, o, |x| c.star.at(x).1, Z4cParams::default(), 0.1, c.fixed).unwrap();
        if c.field {
            let p_cut = 0.04 * c.star.at([0.0; 3]).1[4];
            let dt = 0.25 * c.boxes[0].1;
            f.enable_mhd(MhdParams::new(1.5 / dt), |x, p| {
                let (ax, ay) = star_potential(x, [0.0; 3], p, p_cut, 1.0, amplitude);
                [ax, ay, 0.0]
            })
            .unwrap();
        }
        f
    };
    if !c.field {
        return make(0.0);
    }
    // the amplitude for a largest b²/2p of 10⁻³ (b² grows with its square)
    let mut ratio = 0.0f64;
    for b in make(1.0).fluids.iter().flatten() {
        for (q, bc) in b.q.iter().zip(&b.bc).filter(|(q, _)| q[0] > 1e-6) {
            ratio = ratio.max(0.5 * bc.iter().map(|v| v * v).sum::<f64>() / q[4]);
        }
    }
    make((1e-3 / ratio).sqrt())
}

/// The constraints inside r = 6.5 on the finest box, the matter carried to the points by the same cubic for every way.
fn constraints(f: &FluidTree) -> (f64, f64) {
    let l = f.fluids.len() - 1;
    let (c, g) = (&f.fluids[l][0], &f.tree.levels[l][0].grid);
    let nc = c.nc;
    let m = [-0.0625, 0.5625, 0.5625, -0.0625];
    let source = |i: usize, j: usize, k: usize, _: f64| {
        let mut s = [0.0; 4];
        for q in 0..64 {
            let (a, b, d) = (q / 16, (q / 4) % 4, q % 4);
            let p = ((i + a - 2) * nc + j + b - 2) * nc + k + d - 2;
            let w = m[a] * m[b] * m[d] / c.sqrt_gamma(p);
            s[0] += w * (c.u[p][0] + c.u[p][4]);
            for (s, u) in s[1..].iter_mut().zip(&c.u[p][1..4]) {
                *s += w * u;
            }
        }
        (s[0], [s[1], s[2], s[3]])
    };
    let r = g.constraints_in_shell_with([0.0; 3], -1.0, 6.5, Some(&source));
    (r.hamiltonian_rms, r.momentum_rms)
}

/// ρ at the centre (the mean of the eight cells about it), ⟨ρ⟩ = ∫ρD/∫D, the rest mass.
fn state(f: &FluidTree) -> [f64; 3] {
    let c = &f.fluids[f.fluids.len() - 1][0];
    let i = c.nc / 2 - 1;
    let centre = (0..8).map(|d| c.q[c.idx(i + (d >> 2), i + ((d >> 1) & 1), i + (d & 1))][0]).sum::<f64>() / 8.0;
    let m = f.composite_sum(|f, p, v| f.u[p][0] * v);
    [centre, f.composite_sum(|f, p, v| f.u[p][0] * f.q[p][0] * v) / m, m]
}

/// The x axis of every box at time t, one line per cell: t, level, x, ρ and x of the point, lapse, χ. ρ in the row of cells next to the
/// axis (y = z = half a cell), lapse and χ at the points of the axis.
fn axis(f: &FluidTree, t: f64) -> String {
    let mut out = String::new();
    for (l, (cells, boxes)) in f.fluids.iter().zip(&f.tree.levels).enumerate() {
        let (c, g) = (&cells[0], &boxes[0].grid);
        let (n, nf, m) = (g.n(), g.raw().len() / g.n().pow(3), g.n() / 2);
        for i in 0..c.nc {
            let p = c.idx(i, c.nc / 2, c.nc / 2);
            let u = &g.raw()[nf * ((i * n + m) * n + m)..];
            let x = c.centre_of(p)[0];
            out += &format!("{t:.4} {l} {x:.6} {:.12e} {:.6} {:.12e} {:.12e}\n", c.q[p][0], (i as f64 - m as f64) * g.h(), u[Z_ALPHA], u[Z_CHI]);
        }
    }
    out
}

fn run(a: &[String]) {
    let (name, way, scheme) = (a[0].as_str(), way(&a[1]), a[2].as_str());
    let (h, t_end): (f64, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    let c = case(name, h);
    let dt = 0.25 * c.boxes[0].1;
    let steps = (t_end / dt).ceil() as usize;
    println!("# {name} {} {scheme} h {h} boxes {:?} dt {dt} to {}", way.name(), c.boxes, steps as f64 * dt);
    println!("# t, rho_c/rho_c(0) - 1, <rho>/<rho>(0) - 1, M/M(0) - 1");
    let mut series: Vec<[f64; 4]> = Vec::new();
    let mut first = [0.0; 3];
    let every = ((0.75 / dt).round() as usize).max(1);
    let mut note = |t: f64, s: [f64; 3]| {
        if t == 0.0 {
            first = s;
        }
        let r = [t, s[0] / first[0] - 1.0, s[1] / first[1] - 1.0, s[2] / first[2] - 1.0];
        println!("{:.4} {:+.6e} {:+.6e} {:+.6e}", r[0], r[1], r[2], r[3]);
        series.push(r);
    };
    let clock = std::time::Instant::now();
    let mut f = build(&c, way, scheme);
    note(0.0, state(&f));
    let field = f.magnetic_diagnostics();
    let mut rows = a.get(5).map(|_| axis(&f, 0.0));
    for s in 1..=steps {
        f.step(dt).unwrap();
        if s % every == 0 || s == steps {
            note(s as f64 * dt, state(&f));
            rows.iter_mut().for_each(|r| *r += &axis(&f, s as f64 * dt));
        }
    }
    if let (Some(file), Some(rows)) = (a.get(5), rows) {
        std::fs::write(file, format!("# t, level (0 = coarse), x of the cell, rho, x of the point, lapse, chi\n{rows}")).unwrap();
    }
    let (ham, mom) = constraints(&f);
    let extra = format!(" H {ham:.4e} M {mom:.4e} resets {} floor {} zeroed {} fell_back {}", f.budget.failed_resets(), f.budget.cells[8], f.budget.zero_fluxes, f.budget.fell_back);
    let extra = if c.field {
        let (e, d, l2, _) = f.magnetic_diagnostics();
        format!("{extra} E_mag {:+.4e} div_B {d:.1e} (L2 {l2:.1e}, at the start {:.1e})", e / field.0 - 1.0, field.1)
    } else {
        extra
    };
    let late: Vec<&[f64; 4]> = series.iter().filter(|r| r[0] >= 0.5 * t_end).collect();
    let mean = late.iter().map(|r| r[1]).sum::<f64>() / late.len() as f64;
    let spread = (late.iter().map(|r| (r[1] - mean).powi(2)).sum::<f64>() / late.len() as f64).sqrt();
    let far = series.iter().map(|r| r[2].abs()).fold(0.0, f64::max);
    println!("RESULT {name} {} {scheme} {h} drift {mean:+.4e} oscillation {spread:.4e} mean_density {far:.4e} mass {:+.4e}{extra} seconds_per_step {:.3}", way.name(), series.last().unwrap()[3], clock.elapsed().as_secs_f64() / steps as f64);
}

/// The ways in turn, so that other work on the computer falls on all alike; the shortest of the turns.
fn cost() {
    for name in ["rest-fixed", "rest"] {
        for scheme in SCHEMES {
            let c = case(name, 0.5);
            let mut f = WAYS.map(|w| build(&c, w, scheme));
            let mut best = [f64::INFINITY; 2];
            for _ in 0..8 {
                for (f, b) in f.iter_mut().zip(&mut best) {
                    let t = std::time::Instant::now();
                    f.step(0.25).unwrap();
                    *b = b.min(t.elapsed().as_secs_f64());
                }
            }
            println!("COST {name:10} {scheme:6} seconds per step: {}, / today {}", best.map(|b| format!("{b:.3}")).join(" "), best.map(|b| format!("{:.3}", b / best[0])).join(" "));
        }
    }
}

/// Gas falling into a hole in Kerr–Schild coordinates, the exact stationary flow at the start; the error of the density at t = 1.
fn michel(a: &[String]) {
    let (w, scheme, h) = (way(&a[0]), a[1].as_str(), a[2].parse::<f64>().unwrap());
    let mi = convergence::michel();
    let half = 4.0;
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new((2.0 * half / h).round() as usize + 1, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.fill_from_adm(convergence::michel_adm);
    let prim = |x: [f64; 3]| if norm(x) < convergence::MICHEL_EXCISION { [1e-10, 0.0, 0.0, 0.0, 1e-14] } else { convergence::michel().prim(x) };
    let rec = if scheme == "mc" { Reconstruction::Mc } else { Reconstruction::WenoZ };
    let mut f = FluidTree::new(t, FluidOptions::new(GammaLaw { gamma: mi.gamma }, 1e-10).with_reconstruction(rec).with_coupling(w), prim, Z4cParams::default(), 0.1, true).unwrap();
    f.set_excision(10.0, convergence::MICHEL_EXCISION, [0.0; 3]);
    let steps = (1.0 / (0.15 * h)).ceil() as usize;
    for _ in 0..steps {
        f.step(1.0 / steps as f64).unwrap();
    }
    println!("MICHEL {} {scheme} {h} error {:.4e} resets {}", w.name(), convergence::michel_error(&f), f.strong_field_resets());
}

/// Light gas at rest about a hole of mass 1 (isotropic, the puncture off the points), the spacetime evolving.
fn puncture(a: &[String]) {
    let (w, h, t_end) = (way(&a[0]), a[1].parse::<f64>().unwrap(), a[2].parse::<f64>().unwrap());
    let c = [0.3 * h; 3];
    let boxes = [(16.0, 8.0 * h), (8.0, 4.0 * h), (4.0, 2.0 * h), (2.0, h)];
    let mut t = RefinedTree::new(boxes.iter().map(|&(w, h)| vec![(Z4cGrid::new(2 * (w / h) as usize + 1, h, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect()).unwrap();
    t.levels[0][0].grid.set_radpower(OuterEdge::InteriorRate.radpower());
    let from = move |x: [f64; 3]| norm(std::array::from_fn(|i| x[i] - c[i]));
    t.fill_from_adm(|x| {
        let psi = 1.0 + 0.5 / from(x);
        let g = psi.powi(4);
        ([g, 0.0, 0.0, g, 0.0, g], [0.0; 6], psi.powi(-2), [0.0; 3])
    });
    let o = FluidOptions::new(GammaLaw { gamma: 4.0 / 3.0 }, 1e-10).with_prolongation(Prolongation::Mc).with_failed_recovery(FailedRecovery::KeepDensity).with_coupling(w);
    let mut f = FluidTree::new(t, o, |_| [1e-6, 0.0, 0.0, 0.0, 1e-8], Z4cParams::default(), 0.1, false).unwrap();
    f.set_excision(0.2, 0.4, c);
    let dt = 0.25 * 8.0 * h;
    let steps = (t_end / dt).ceil() as usize;
    // the mean density in a shell of thickness 2/8 about r = 1, by volume; the largest density outside r = 0.5; the rest mass outside
    let state = |f: &FluidTree| {
        let (s, v) = [0, 1].map(|k| f.composite_sum(|b, p, vol| if (from(b.centre_of(p)) - 1.0).abs() < 0.125 { if k == 0 { b.q[p][0] * vol } else { vol } } else { 0.0 })).into();
        let peak = f.fluids.iter().flatten().flat_map(|b| (0..b.q.len()).filter(|&p| from(b.centre_of(p)) > 0.5).map(|p| b.q[p][0])).fold(0.0, f64::max);
        [s / v, peak, f.rest_mass_outside(c, 0.5), f.rest_mass_outside(c, 1.0)]
    };
    println!("# puncture {} h {h}: t, density at r = 1, largest density outside 0.5, rest mass outside 0.5, outside 1, lapse at r = 0.5", w.name());
    let clock = std::time::Instant::now();
    let mut last = [0.0; 4];
    for s in 0..=steps {
        if s > 0 {
            if let Err(e) = f.step(dt) {
                println!("STOPPED at t = {}: {e}", s as f64 * dt);
                return;
            }
        }
        if s % ((0.5 / dt).round() as usize).max(1) == 0 || s == steps {
            last = state(&f);
            println!("{:.4} {:.8e} {:.8e} {:.8e} {:.8e} {:.6e}", s as f64 * dt, last[0], last[1], last[2], last[3], f.lapse_at([c[0] + 0.5, c[1], c[2]]));
        }
    }
    // the cells that count (no child over them) by distance: how many, the least and the largest density, the volume by √γ, at the atmosphere
    for (r0, r1) in [(0.0, 0.25), (0.25, 0.4), (0.4, 0.5), (0.5, 0.75), (0.75, 1.0), (1.0, 2.0)] {
        let (mut n, mut thin, mut low, mut high) = (0, 0, f64::INFINITY, 0.0f64);
        for b in f.fluids.iter().flatten() {
            for p in (0..b.q.len()).filter(|&p| (b.composite.is_empty() || b.composite[p]) && (r0..r1).contains(&from(b.centre_of(p)))) {
                n += 1;
                thin += (b.q[p][0] <= 1.0001e-10) as usize;
                (low, high) = (low.min(b.q[p][0]), high.max(b.q[p][0]));
            }
        }
        println!("SHELL {} {h} r {r0} to {r1}: {n} cells, {thin} at the atmosphere, density {low:.4e} to {high:.4e}", w.name());
    }
    println!("{}", f.budget.summary());
    println!("PUNCTURE {} {h} density_at_1 {:.6e} peak {:.6e} mass_outside_0.5 {:.6e} mass_outside_1 {:.6e} resets {} strong {} zeroed {} seconds_per_step {:.2}", w.name(), last[0], last[1], last[2], last[3], f.budget.failed_resets(), f.strong_field_resets(), f.budget.zero_fluxes, clock.elapsed().as_secs_f64() / steps as f64);
}

fn series(a: &[String]) {
    let o = roemer_core::run::output::RunOutput::read(std::path::Path::new(&a[0])).unwrap();
    let s = o.series(&a[1]).unwrap();
    println!("{}", s.columns.join(" "));
    for r in &s.rows {
        println!("{}", r.iter().map(|v| format!("{v:.6e}")).collect::<Vec<_>>().join(" "));
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(String::as_str) {
        Some("force") => force(),
        Some("rates") => rates(),
        Some("stress") => stress(),
        Some("hole") => hole(),
        Some("cost") => cost(),
        Some("run") => run(&a[1..]),
        Some("michel") => michel(&a[1..]),
        Some("puncture") => puncture(&a[1..]),
        Some("series") => series(&a[1..]),
        _ => panic!("force, rates, stress, hole, cost, run, michel, puncture or series"),
    }
}
