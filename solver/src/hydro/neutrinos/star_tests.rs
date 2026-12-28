//! The leakage of a hot star against its limit for zero spacing (`verification/neutrino-leakage-convergence/`).
//!
//! In a sphere whose opacity falls outwards the optical depth along city-block paths ([`sweep`]) tends to the least of the depths
//! along the coordinate axes (Ruffert et al. 1996, the text after A21), not to the depth along the radius: of all paths of a given
//! length in steps along the axes the straight one along the axis of the largest |x_i| is the farthest out at every length.
use super::*;
use super::tests::{flat_tree, leak_eos};
use crate::hydro::eos::ln;
use crate::hydro::eos::tabulated::Table;
use crate::hydro::fluid3d::Tov;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::fluid_tree::FluidTree;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::Z4cParams;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

const RHO_ATM: f64 = 1e-10;
/// Everything outside this radius is the atmosphere.
const OUT: f64 = 7.2;
/// The shells of the luminosity's shares (the last two ends: the hot matter's surface and `OUT`).
const SHELLS: [f64; 5] = [6.25, 6.5, 6.6, 6.7, 6.8];
const NSH: usize = SHELLS.len() + 2;

/// The hot star of `leakage_with_a_real_table`.
struct Star {
    t: &'static Table,
    eos: Eos,
    tov: Tov,
    p: [f64; NP],
    /// The radius at which ρ = 10¹⁰ g/cm³: hot within, cold outside.
    surface: f64,
    /// Energies redshifted to infinity (one more lapse than [`emission`]).
    far: bool,
}

/// What the leakage needs at a radius.
#[derive(Clone, Copy)]
struct State {
    rho: f64,
    y: f64,
    ye: f64,
    comp: [f64; NC],
    /// ψ² (proper length over coordinate length) and α√γ.
    psi2: f64,
    vol: f64,
    alpha: f64,
}

/// [L_νe, L_ν̄e, L_νx, N_νe, N_ν̄e, N_νx] as [`emission`], per shell.
type Shares = [[f64; 6]; NSH];

fn total(s: &Shares) -> [f64; 6] {
    std::array::from_fn(|k| s.iter().map(|v| v[k]).sum())
}

fn add(a: &mut Shares, b: &Shares, w: f64) {
    for (x, y) in a.iter_mut().zip(b) {
        for k in 0..6 {
            x[k] += w * y[k];
        }
    }
}

impl Star {
    fn new(path: &str) -> Self {
        let t = crate::hydro::eos::tabulated::load(std::path::Path::new(path), 0.01).unwrap();
        let eos = Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 0.01, -1.0));
        let tov = Tov::solve_eos(&eos, 0.0, 8e14 / DENSITY_UNIT_CGS);
        let (mut a, mut b) = (1.0, OUT);
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if tov.at([m, 0.0, 0.0]).1[0] > 1e10 / DENSITY_UNIT_CGS { a = m } else { b = m }
        }
        Self { t, eos, tov, p: Leakage::default().params(), surface: 0.5 * (a + b), far: false }
    }

    fn state(&self, r: f64, hot: bool) -> State {
        let (m, q) = self.tov.at([r, 0.0, 0.0]);
        let (rho, psi4) = (q[0].max(RHO_ATM), m.0[0]);
        let (y, ye) = (ln(if hot { 10.0 } else { 0.01 }), self.t.cold_ye(rho));
        State { rho, y, ye, comp: self.t.composition_at(rho, y, ye), psi2: psi4.sqrt(), vol: m.2 * psi4 * psi4.sqrt(), alpha: m.2 }
    }

    fn kappa(&self, s: &State, tau: &[f64; NTAU]) -> [f64; NTAU] {
        let k = cell_rates(&self.p, s.rho, s.y, s.ye, &s.comp, tau, true).kappa;
        k.map(|k| k * s.psi2)
    }

    /// Energy and number per coordinate time and volume, as [`emission`].
    fn emitted(&self, s: &State, tau: &[f64; NTAU]) -> [f64; 6] {
        if s.rho <= RHO_ATM {
            return [0.0; 6];
        }
        let r = cell_rates(&self.p, s.rho, s.y, s.ye, &s.comp, tau, false);
        let a = s.vol * LENGTH_UNIT_CGS.powi(3);
        let k = [1.0, 1.0, 4.0];
        std::array::from_fn(|i| if i < 3 { a * r.q_eff[i] * k[i] * MEV_ERG * if self.far { s.alpha } else { 1.0 } } else { a * r.r_eff[i - 3] * k[i - 3] })
    }

    fn shell(&self, r: f64, hot: bool) -> usize {
        if !hot { NSH - 1 } else { SHELLS.iter().position(|&e| r < e).unwrap_or(NSH - 2) }
    }

    /// The depth one step of coordinate length `ds` farther in, from the depth and κψ² at the step's outer end.
    fn step_in(&self, s: &State, tau: &[f64; NTAU], ko: &[f64; NTAU], ds: f64) -> ([f64; NTAU], [f64; NTAU]) {
        let mut new = *tau;
        for _ in 0..200 {
            let k = self.kappa(s, &new);
            let next: [f64; NTAU] = std::array::from_fn(|j| tau[j] + ds * (0.5 * (ko[j] + k[j])));
            let done = (0..NTAU).all(|j| (next[j] - new[j]).abs() <= 1e-13 * next[j]);
            new = next;
            if done {
                break;
            }
        }
        (new, self.kappa(s, &new))
    }

    /// Along the line at the distance `b` from an axis, from outside down to x = `lo`, in steps of about `dx`:
    /// ∫ weight(x) · emitted dx per shell. The surface is a node, with the state of each side.
    fn line(&self, b: f64, lo: f64, dx: f64, weight: &dyn Fn(f64) -> f64) -> Shares {
        let mut out = [[0.0; 6]; NSH];
        let end = |r: f64| (r * r - b * b).max(0.0).sqrt();
        let (xo, xs) = (end(OUT), end(self.surface).max(lo));
        let mut tau = [0.0; NTAU];
        for (from, to, hot) in [(xo, xs, false), (xs, lo, true)] {
            if from <= to {
                continue;
            }
            let n = ((from - to) / dx).ceil() as usize;
            let d = (from - to) / n as f64;
            let at = |i: usize| {
                let x = if i == n { to } else { from - i as f64 * d };
                (x, (x * x + b * b).sqrt())
            };
            let (x, r) = at(0);
            let s = self.state(r, hot);
            let mut k = self.kappa(&s, &tau);
            let mut last = (self.emitted(&s, &tau), weight(x), self.shell(r, hot));
            for i in 1..=n {
                let (x, r) = at(i);
                let s = self.state(r, hot);
                (tau, k) = self.step_in(&s, &tau, &k, d);
                let now = (self.emitted(&s, &tau), weight(x), self.shell(r, hot));
                for v in 0..6 {
                    out[last.2][v] += 0.5 * d * last.1 * last.0[v];
                    out[now.2][v] += 0.5 * d * now.1 * now.0[v];
                }
                last = now;
            }
        }
        out
    }

    /// Reference R: depths along the radius.
    fn along_the_radius(&self, dr: f64) -> Shares {
        self.line(0.0, 0.0, dr, &|r| 4.0 * std::f64::consts::PI * r * r)
    }

    /// The leakage on cells of size `h` along the radius (centres at (i + ½)h), each cell with one state, the depths by the
    /// sum of ½(κ + κ') h over the cells' centres as in [`sweep`].
    fn radial_cells(&self, h: f64) -> Shares {
        let mut out = [[0.0; 6]; NSH];
        let mut tau = [0.0; NTAU];
        let sky = self.state(OUT, false);
        let mut k = self.kappa(&sky, &tau);
        for i in (0..(OUT / h).ceil() as usize).rev() {
            let r = (i as f64 + 0.5) * h;
            let hot = r < self.surface;
            let s = self.state(r, hot);
            (tau, k) = self.step_in(&s, &tau, &k, h);
            let e = self.emitted(&s, &tau);
            let shell = 4.0 * std::f64::consts::PI * h * (r * r + h * h / 12.0);
            for v in 0..6 {
                out[self.shell(r, hot)][v] += shell * e[v];
            }
        }
        out
    }

    /// Reference A: depths along the axis of the largest |x_i|, the limit of the city-block paths. Six pyramids; in one, the lines
    /// parallel to its axis at the distance b, of whose circle the part with |y|, |z| ≤ x lies in the pyramid.
    fn along_the_axes(&self, db: f64, dx: f64) -> Shares {
        let bmax = OUT * (2.0f64 / 3.0).sqrt();
        let n = (bmax / db).ceil() as usize;
        let d = bmax / n as f64;
        let lines: Vec<Shares> = (0..n)
            .into_par_iter()
            .map(|i| {
                let b = (i as f64 + 0.5) * d;
                let angle = move |x: f64| if x >= b { 2.0 * std::f64::consts::PI } else { (2.0 * std::f64::consts::PI - 8.0 * (x / b).acos()).max(0.0) };
                self.line(b, b / 2f64.sqrt(), dx, &|x| 6.0 * b * d * angle(x))
            })
            .collect();
        let mut out = [[0.0; 6]; NSH];
        lines.iter().for_each(|l| add(&mut out, l, 1.0));
        out
    }

    /// Heat a box and give it the Y_e of the cold slice, as `leakage_with_a_real_table`.
    fn heat(&self, f: &mut CellFluid) {
        for q in 0..f.u.len() {
            if f.q[q][0] > 1e10 / DENSITY_UNIT_CGS {
                f.temp[q] = ln(10.0);
            }
        }
        for q in 0..f.u.len() {
            if f.q[q][0] > f.rho_atm_at(q) {
                let ye = self.t.cold_ye(f.q[q][0]);
                f.set_ye(q, ye);
            }
        }
    }

    fn shares(&self, f: &CellFluid, counted: impl Fn([usize; 3]) -> f64) -> Shares {
        let mut out = [[0.0; 6]; NSH];
        for (q, e) in emission(f, &self.p).iter().enumerate() {
            let w = counted([q / (f.nc * f.nc), (q / f.nc) % f.nc, q % f.nc]) * f.h.powi(3);
            let x = f.centre_of(q);
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            for k in 0..6 {
                out[self.shell(r, r < self.surface)][k] += w * e[k];
            }
        }
        out
    }

    /// The program on one box around the whole star. Returns also the sweeps.
    fn full_box(&self, h: f64) -> (Shares, usize) {
        let n = 2 * ((OUT / h).ceil() as usize + 3) + 1;
        let mut tree = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
        tree.fill_from_adm(|x| self.tov.at(x).0);
        let mut ft = FluidTree::new(tree, FluidOptions::new(self.eos, RHO_ATM), |x| self.tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        self.heat(&mut ft.fluids[0][0]);
        let (its, change) = ft.enable_leakage(Leakage::default()).unwrap();
        assert!(change < 1e-8);
        let s = self.shares(&ft.fluids[0][0], |_| 1.0);
        let (a, b) = (total(&s), ft.luminosities(false));
        assert!((0..6).all(|k| (a[k] / b[k] - 1.0).abs() < 1e-10));
        (s, its)
    }

    /// The program's box functions on one octant, whose ghost cells beyond x, y, z = 0 are the mirrored cells.
    fn octant(&self, h: f64) -> (Shares, usize) {
        let g = 2;
        let n = (OUT / h).ceil() as usize + 3 + g + 1;
        let o = [(0.5 * (n - 1) as f64 - g as f64) * h; 3];
        let mut grid = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        grid.fill_from_adm(|x| self.tov.at([x[0] + o[0], x[1] + o[1], x[2] + o[2]]).0);
        let mut f = CellFluid::new(&grid, o, FluidOptions::new(self.eos, RHO_ATM), |x| self.tov.at(x).1);
        drop(grid);
        assert_eq!(f.ghost(), g);
        self.heat(&mut f);
        f.tau = vec![[0.0; NTAU]; f.u.len()];
        let nc = f.nc;
        let mirror = |i: usize| if i < g { 2 * g - 1 - i } else { i };
        for it in 1.. {
            let k = opacities(&f, &self.p);
            let mut t = sweep(&f, &k);
            for q in 0..t.len() {
                let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                if c.iter().any(|&i| i < g) {
                    t[q] = t[(mirror(c[0]) * nc + mirror(c[1])) * nc + mirror(c[2])];
                }
            }
            let e: f64 = t.iter().zip(&f.tau).flat_map(|(a, b)| (0..NTAU).map(move |j| if a[j] > 0.0 { ((a[j] - b[j]) / a[j]).powi(2) } else { 0.0 })).sum();
            f.tau = t;
            if e.sqrt() < 1e-9 {
                return (self.shares(&f, |c| if c.iter().all(|&i| i >= g) { 8.0 } else { 0.0 }), it);
            }
        }
        unreachable!()
    }

    /// The same discrete equations on the cells i ≥ j ≥ k of an octant (centres at half-odd multiples of h), solved plane by plane from outside;
    /// the metric is that of the cells' centres.
    fn wedge(&self, h: f64) -> Shares {
        let ni = (OUT / h).ceil() as usize;
        let at = |j: usize, k: usize| j * (j + 1) / 2 + k;
        type Cell = ([f64; NTAU], [f64; NTAU], State);
        // the plane beyond the last: the atmosphere, transparent to the outside (depth 0)
        let sky = self.state(OUT, false);
        let mut outer: Vec<Cell> = vec![([0.0; NTAU], self.kappa(&sky, &[0.0; NTAU]), sky); (ni + 1) * (ni + 2) / 2];
        let mut out = [[0.0; 6]; NSH];
        for i in (0..ni).rev() {
            let list: Vec<(usize, usize)> = (0..=i).flat_map(|j| (0..=j).map(move |k| (j, k))).collect();
            let radius = |j: usize, k: usize| h * [i, j, k].iter().map(|&c| (c as f64 + 0.5).powi(2)).sum::<f64>().sqrt();
            // first the step from the plane outside alone, then the neighbours in the plane
            let best = |j: usize, k: usize, me: &Cell, same: Option<&[Cell]>| -> Cell {
                let s = me.2;
                let mut nb: Vec<&Cell> = Vec::with_capacity(5);
                nb.push(&outer[at(j, k)]);
                if let Some(p) = same {
                    if j < i {
                        nb.push(&p[at(j + 1, k)]);
                    } else {
                        nb.push(&outer[at(i, k)]);
                    }
                    if k < j {
                        nb.push(&p[at(j, k + 1)]);
                    }
                    if j > k {
                        nb.push(&p[at(j - 1, k)]);
                    }
                    if k > 0 {
                        nb.push(&p[at(j, k - 1)]);
                    }
                }
                let mut tau = me.0;
                for _ in 0..200 {
                    let kap = self.kappa(&s, &tau);
                    let next: [f64; NTAU] = std::array::from_fn(|c| nb.iter().map(|n| n.0[c] + h * (0.5 * (kap[c] + n.1[c]))).fold(f64::INFINITY, f64::min));
                    let done = (0..NTAU).all(|c| (next[c] - tau[c]).abs() <= 1e-12 * next[c]);
                    tau = next;
                    if done {
                        break;
                    }
                }
                (tau, self.kappa(&s, &tau), s)
            };
            let mut plane: Vec<Cell> = list
                .par_iter()
                .map(|&(j, k)| {
                    let r = radius(j, k);
                    let s = self.state(r, r < self.surface);
                    best(j, k, &(outer[at(j, k)].0, [0.0; NTAU], s), None)
                })
                .collect();
            let mut rounds = 0;
            loop {
                let next: Vec<Cell> = list.par_iter().map(|&(j, k)| best(j, k, &plane[at(j, k)], Some(&plane))).collect();
                let e = next.iter().zip(&plane).flat_map(|(a, b)| (0..NTAU).map(move |c| (a.0[c] - b.0[c]).abs() / a.0[c].max(1e-300))).fold(0.0, f64::max);
                plane = next;
                if e < 1e-10 {
                    break;
                }
                rounds += 1;
                assert!(rounds < 10_000, "plane {i} does not settle: {e:e}");
            }
            // no cell of the plane outside has a shorter way through this plane
            for (q, &(j, k)) in outer.iter().zip((0..=i + 1).flat_map(|j| (0..=j).map(move |k| (j, k))).collect::<Vec<_>>().iter()) {
                if j <= i {
                    let p = &plane[at(j, k)];
                    assert!((0..NTAU).all(|c| p.0[c] + h * (0.5 * (p.1[c] + q.1[c])) >= q.0[c] * (1.0 - 1e-9)));
                }
            }
            for (&(j, k), c) in list.iter().zip(&plane) {
                let r = radius(j, k);
                let e = self.emitted(&c.2, &c.0);
                let copies = if i == j && j == k { 8.0 } else if i == j || j == k { 24.0 } else { 48.0 };
                for v in 0..6 {
                    out[self.shell(r, r < self.surface)][v] += copies * h.powi(3) * e[v];
                }
            }
            outer = plane;
        }
        out
    }
}

fn line_of(name: &str, s: &Shares, a: Option<&[f64; 6]>) {
    let l = total(s);
    let mean = [0, 1, 2].map(|k| l[k] / l[3 + k] / MEV_ERG);
    print!("{name:34} L {:.5e} {:.5e} {:.5e}  N {:.5e} {:.5e} {:.5e}  mean {:.3} {:.3} {:.3}", l[0], l[1], l[2], l[3], l[4], l[5], mean[0], mean[1], mean[2]);
    if let Some(a) = a {
        print!("  L/A - 1 {:+.4} {:+.4} {:+.4}", l[0] / a[0] - 1.0, l[1] / a[1] - 1.0, l[2] / a[2] - 1.0);
    }
    println!();
    for k in 0..3 {
        println!("{:34}   share of L({}) by shell: {}", "", ["nu_e", "anti-nu_e", "nu_x"][k], s.iter().map(|v| format!("{:.4}", v[k] / l[k])).collect::<Vec<_>>().join(" "));
    }
}

/// The study: `NR_EOS_TABLE=… cargo test --release … the_hot_star_s_convergence -- --ignored --nocapture`;
/// FULL, OCTANT and WEDGE: the spacings of the full box, the octant and the own solver.
#[test]
#[ignore = "needs a stellarcollapse.org table: NR_EOS_TABLE=path; minutes"]
fn the_hot_star_s_convergence() {
    let Ok(path) = std::env::var("NR_EOS_TABLE") else { return };
    let mut s = Star::new(&path);
    let clock = std::time::Instant::now();
    println!("surface of the hot matter r = {:.6}, star's r = {:.6}; shells end at {SHELLS:?}, the surface, {OUT}", s.surface, s.tov.radius_isotropic);
    println!("depth's length, density by radius:");
    for r in [6.3, 6.5, 6.6, 6.65, 6.7, 6.75, 6.8, 6.85] {
        let q = s.state(r, true);
        println!("  r = {r}: rho {:.3e} g/cm^3, Ye {:.4}, kappa psi^2 of the transparent gas {:?}", q.rho * DENSITY_UNIT_CGS, q.ye, s.kappa(&q, &[0.0; NTAU]).map(|k| (k * 1e4).round() / 1e4));
    }
    for d in [2e-3, 1e-3, 5e-4] {
        line_of(&format!("R, steps {d}"), &s.along_the_radius(d), None);
    }
    line_of("A, steps 0.02, 0.002", &s.along_the_axes(0.02, 2e-3), None);
    let a = s.along_the_axes(0.01, 1e-3);
    let at = total(&a);
    line_of("A, steps 0.01, 0.001", &a, None);
    line_of("R against A", &s.along_the_radius(5e-4), Some(&at));
    s.far = true;
    for (name, l) in [("R", total(&s.along_the_radius(5e-4))), ("A, steps 0.02, 0.002", total(&s.along_the_axes(0.02, 2e-3))), ("A", total(&s.along_the_axes(0.01, 1e-3)))] {
        println!("at infinity, {name}: L {:.4e} {:.4e} {:.4e}", l[0], l[1], l[2]);
    }
    s.far = false;
    let r = total(&s.along_the_radius(5e-4));
    println!("cells along the radius: spacing, L/R - 1; the average over 16 positions of the surface in its cell and the largest");
    for h in [0.6, 0.3, 0.15, 0.075, 0.0375, 0.01875, 0.009375, 0.0046875] {
        let all: Vec<[f64; 6]> = (0..16).map(|m| total(&s.radial_cells(h * (1.0 + (m as f64 - 7.5) / 16.0 * h / 7.0)))).collect();
        let e = |k: usize| (all.iter().map(|l| l[k] / r[k] - 1.0).sum::<f64>() / 16.0, all.iter().map(|l| (l[k] / r[k] - 1.0).abs()).fold(0.0, f64::max));
        println!("  {h:9}: {}", [0, 1, 2].map(|k| format!("{:+.4} ({:.4})", e(k).0, e(k).1)).join("  "));
    }
    println!("{:.0} s", clock.elapsed().as_secs_f64());
    let list = |v: &str, d: &str| -> Vec<f64> { std::env::var(v).unwrap_or(d.into()).split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect() };
    let mut full = Vec::new();
    for h in list("FULL", "0.6,0.3,0.15") {
        let (l, its) = s.full_box(h);
        full.push((h, total(&l)));
        line_of(&format!("program, h {h}, {its} sweeps"), &l, Some(&at));
        println!("{:.0} s", clock.elapsed().as_secs_f64());
    }
    for h in list("OCTANT", "0.15,0.075") {
        let (l, its) = s.octant(h);
        if let Some((_, f)) = full.iter().find(|(g, _)| *g == h) {
            println!("octant against the full box, h {h}: largest relative difference {:.1e}", (0..6).map(|k| (total(&l)[k] / f[k] - 1.0).abs()).fold(0.0, f64::max));
        }
        line_of(&format!("octant, h {h}, {its} sweeps"), &l, Some(&at));
        println!("{:.0} s", clock.elapsed().as_secs_f64());
    }
    for h in list("WEDGE", "0.6,0.3,0.15,0.075,0.0375,0.01875") {
        line_of(&format!("own solver, h {h}"), &s.wedge(h), Some(&at));
        println!("{:.0} s", clock.elapsed().as_secs_f64());
    }
}

/// Two spheres in flat space with a given opacity, R = 1: κ = κ₀ and κ = κ₀(1 − r²)². The program's sweeps against the depth along the nearest
/// axis, whose integral is a closed formula, and against the depth along the radius.
#[test]
fn sweeps_converge_to_the_depth_along_the_nearest_axis() {
    let k0 = 50.0;
    for smooth in [false, true] {
        // ∫ κ ds from x to the surface along the line at the distance b from the axis
        let depth = |x: f64, b2: f64| {
            let e = (1.0 - b2).max(0.0);
            let (l, f) = (e.sqrt(), |s: f64| if smooth { e * e * s - 2.0 * e * s.powi(3) / 3.0 + s.powi(5) / 5.0 } else { s });
            if x < l { k0 * (f(l) - f(x)) } else { 0.0 }
        };
        let mut errors = Vec::new();
        for h in [0.1, 0.05, 0.025] {
            let n = 2 * (1.0f64 / h).round() as usize + 9;
            let mut ft = FluidTree::new(flat_tree(&[vec![(n, h, [0.0; 3])]]), FluidOptions::new(leak_eos(), 1e-10), |_| [1e-11, 0.0, 0.0, 0.0, 0.0], Z4cParams::default(), 0.1, true).unwrap();
            let f = &mut ft.fluids[0][0];
            let r2 = |x: [f64; 3]| x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
            let kappa: Vec<[f64; NTAU]> = (0..f.u.len()).map(|q| [if r2(f.centre_of(q)) < 1.0 { k0 * if smooth { (1.0 - r2(f.centre_of(q))).powi(2) } else { 1.0 } } else { 0.0 }; NTAU]).collect();
            f.tau = vec![[0.0; NTAU]; f.u.len()];
            loop {
                let t = sweep(f, &kappa);
                let same = t == f.tau;
                f.tau = t;
                if same {
                    break;
                }
            }
            let (mut worst, mut outside, mut ratio, mut mean, mut limit) = (0.0f64, 0.0f64, (f64::INFINITY, 0.0f64), [0.0; 2], 0.0f64);
            for q in 0..f.u.len() {
                let x = f.centre_of(q).map(f64::abs);
                let m = x[0].max(x[1]).max(x[2]);
                if r2(x) >= 1.0 {
                    continue;
                }
                let (axis, radial) = (depth(m, r2(x) - m * m), depth(r2(x).sqrt(), 0.0));
                worst = worst.max((f.tau[q][0] - axis).abs());
                outside = outside.max(radial - f.tau[q][0]).max(f.tau[q][0] - 3f64.sqrt() * radial);
                if r2(x) < 0.81 {
                    ratio = (ratio.0.min(f.tau[q][0] / radial), ratio.1.max(f.tau[q][0] / radial));
                    limit = limit.max(axis / radial);
                    mean = [mean[0] + f.tau[q][0], mean[1] + radial];
                }
            }
            println!("{} sphere, h {h}: largest error against the nearest axis {:.3e} of the depth at the centre ({:.3} kappa_0 h); depth over that along the radius (r < 0.9) {:.4} to {:.4} (largest of the limit at these cells {limit:.4}), mean {:.4}", if smooth { "smooth" } else { "uniform" }, worst / depth(0.0, 0.0), worst / (k0 * h), ratio.0, ratio.1, mean[0] / mean[1]);
            errors.push(worst / depth(0.0, 0.0));
            // between the depth along the radius and sqrt 3 times it, up to that error
            assert!(outside <= worst, "{outside} {worst}");
            assert!(smooth || worst <= k0 * h * (1.0 + 1e-12), "{worst}");
        }
        let order = (errors[1] / errors[2]).log2();
        println!("  order {:.2}, {order:.2}", (errors[0] / errors[1]).log2());
        assert!(!smooth || (order > 1.8 && errors[2] < 0.01), "{errors:?}");
    }
}

/// The leakage of the hot star of `leakage_with_a_real_table` on cells along the radius, fine enough for the layer that the neutrinos
/// leave, against the integral along the radius computed here (its error: half the steps). For each spacing 16 positions of the hot
/// matter's surface in its cell; the error is the average of theirs.
#[test]
#[ignore = "needs a stellarcollapse.org table: NR_EOS_TABLE=path"]
fn leakage_converges_on_cells_that_resolve_the_surface() {
    let Ok(path) = std::env::var("NR_EOS_TABLE") else { return };
    let s = Star::new(&path);
    let (r, half) = (total(&s.along_the_radius(5e-4)), total(&s.along_the_radius(1e-3)));
    assert!((0..6).all(|k| (half[k] / r[k] - 1.0).abs() < 1e-3), "the reference: {r:?} {half:?}");
    let error = |h: f64| -> [f64; 6] {
        let all: Vec<[f64; 6]> = (0..16).map(|m| total(&s.radial_cells(h * (1.0 + (m as f64 - 7.5) / 16.0 * h / s.surface)))).collect();
        std::array::from_fn(|k| all.iter().map(|l| l[k] / r[k] - 1.0).sum::<f64>() / 16.0)
    };
    let (a, b) = (error(0.01875), error(0.009375));
    println!("L and N on cells against the integral: h = 0.01875 {a:.4?}, h = 0.009375 {b:.4?}");
    for k in 0..6 {
        assert!(a[k].abs() < 0.1 && b[k].abs() < 0.4 * a[k].abs(), "{k}: {} {}", a[k], b[k]);
    }
}
