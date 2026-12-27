//! Published boson and Proca stars against the repaired solvers: `verification/blind-stars-0.16`, which says where each number comes from.
//!
//! A family of stars has one parameter, its central amplitude p, and all printed numbers are rounded. So of the family the star is taken whose largest
//! difference over all printed numbers of one row, in units of their last digits, is smallest. Usage: blind_stars_2 GROUP [STAR], a group being one table;
//! blind_stars_2 list GROUP prints its stars, blind_stars_2 family GROUP STAR FROM TO NUMBER a piece of the family without any fit.
use numerical_relativity::fields::complex_scalar::Potential;
use numerical_relativity::fields::proca::star::{ProcaStar, SolveOptions as ProcaOptions};
use numerical_relativity::initial_data::boson_star::{BosonStar, SolveOptions};
use std::cell::Cell;
use std::f64::consts::PI;

/// What is computed of every star, in units of the paper (see `Case::scale`).
const COLUMNS: [&str; 9] = ["centre", "omega", "M", "Q", "R99", "R98", "RN", "r99_isotropic", "light_ring"];
type Values = [f64; 9];
/// Unit of a number that was the authors' input and is exact.
const EXACT: f64 = 1e-6;
/// Largest relative difference of the mass from the one its matter gives.
const KOMAR: f64 = 1e-5;

#[derive(Clone, Copy)]
enum Matter {
    Boson(Potential),
    Proca,
}

#[derive(Clone)]
struct Case {
    name: String,
    matter: Matter,
    /// Factors from the solver's centre, ω, M, Q and radii to the paper's.
    scale: [f64; 5],
    /// Printed value and unit of the last digit.
    printed: [Option<(f64, f64)>; 9],
    /// Range of the solver's central amplitude, and number of starting points.
    range: (f64, f64),
    points: usize,
}

thread_local! {
    static RETURNED: Cell<usize> = const { Cell::new(0) };
    static WRONG: Cell<usize> = const { Cell::new(0) };
}

/// Radius at which the increasing column `m` has the part `part` of its last value.
fn radius(m: &[f64], part: f64, dr: f64) -> f64 {
    let goal = part * m[m.len() - 1];
    let k = m.iter().position(|v| *v >= goal).unwrap_or(m.len() - 1).max(1);
    (k as f64 - 1.0 + (goal - m[k - 1]) / (m[k] - m[k - 1])) * dr
}

/// Integral from the centre to every second point (Simpson), as a column with step 2 dr.
fn running(dr: f64, n: usize, f: impl Fn(usize) -> f64) -> Vec<f64> {
    let mut out = vec![0.0];
    for i in 0..(n - 1) / 2 {
        out.push(out[i] + dr / 3.0 * (f(2 * i) + 4.0 * f(2 * i + 1) + f(2 * i + 2)));
    }
    out
}

fn note(name: &str, p: f64, mass: f64, komar: f64, nodes_right: bool) {
    RETURNED.set(RETURNED.get() + 1);
    let off = (komar / mass - 1.0).abs();
    if !(off < KOMAR) || !nodes_right {
        WRONG.set(WRONG.get() + 1);
        eprintln!("{name}: the star returned at {p:.12} is no solution: mass from its matter off by {off:.1e}, nodes right: {nodes_right}");
    }
}

fn boson(name: &str, s: &BosonStar) -> Values {
    let n = s.areal.len();
    let at = |k: usize| (k as f64 * s.dr, &s.areal[k]);
    let x = |r: f64, m: f64| if r > 0.0 { 1.0 / (1.0 - 2.0 * m / r).sqrt() } else { 1.0 };
    // the mass from the matter alone, which the solver does not use: 4π ∫ e^Φ X r² (ρ + S) dr
    let komar = running(s.dr, n, |k| {
        let (r, y) = at(k);
        let a2 = y[2] * y[2];
        4.0 * PI * y[1].exp() * x(r, y[0]) * r * r * (2.0 * s.omega * s.omega * (-2.0 * y[1]).exp() * a2 - s.potential.eval(a2).0)
    });
    note(name, s.a_ctr, s.mass, komar[komar.len() - 1], s.areal.iter().all(|y| y[2] > 0.0));
    let charge = running(s.dr, n, |k| {
        let (r, y) = at(k);
        4.0 * PI * x(r, y[0]) * r * r * s.omega * y[2] * y[2] * (-y[1]).exp()
    });
    let mass: Vec<f64> = s.areal.iter().map(|y| y[0]).collect();
    // isotropic radius R of the areal radius r99 = R ψ(R)²
    let (mut lo, mut hi) = (0.0, s.r99);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let psi = s.isotropic(mid)[4];
        if mid * psi * psi < s.r99 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    [s.a_ctr, s.omega, s.mass, s.number, s.r99, radius(&mass, 0.98, s.dr), radius(&charge, 0.99, 2.0 * s.dr), lo, f64::NAN]
}

fn proca(name: &str, s: &ProcaStar) -> Values {
    let n = s.areal.len();
    // the mass from the matter alone: 4π ∫ σ r² (ρ + S) dr with ρ + S = (f′ − ωg)²/σ² + 2 f²/(Nσ²)
    let komar = running(s.dr, n, |k| {
        let r = k as f64 * s.dr;
        if k == 0 {
            return 0.0;
        }
        let [m, sg, f, g, fp, _, _] = s.areal[k];
        let nn = 1.0 - 2.0 * m / r;
        4.0 * PI * r * r / sg * ((fp - s.omega * g).powi(2) + 2.0 * f * f / nn)
    });
    let nodes = |c: usize| s.areal[1..].windows(2).filter(|w| w[0][c] * w[1][c] < 0.0).count();
    note(name, s.phi_c, s.mass, komar[komar.len() - 1], nodes(2) == 1 && nodes(3) == 0);
    let mass: Vec<f64> = s.areal.iter().map(|y| y[0]).collect();
    // inner light ring: the first minimum of σ²N/r² from the centre
    let v = |k: usize| {
        let r = k as f64 * s.dr;
        s.areal[k][1].powi(2) * (1.0 - 2.0 * s.areal[k][0] / r) / (r * r)
    };
    let ring = (2..n - 1).find(|&k| v(k) < v(k - 1) && v(k) <= v(k + 1)).map_or(f64::NAN, |k| {
        let (a, b, c) = (v(k - 1), v(k), v(k + 1));
        (k as f64 + 0.5 * (a - c) / (a - 2.0 * b + c)) * s.dr
    });
    // the centre: f(0) with σ(∞) = 1
    [s.areal[0][2], s.omega, s.mass, s.charge, s.r99, radius(&mass, 0.98, s.dr), f64::NAN, f64::NAN, ring]
}

impl Case {
    /// Radial step and outer radius at the central amplitude p, fixed in the plan.
    fn step(&self, p: f64) -> (f64, f64) {
        match self.matter {
            Matter::Boson(Potential::Solitonic { .. }) => (1e-3, 400.0),
            Matter::Boson(_) => (2.5e-4, 400.0),
            Matter::Proca if p <= 0.3 => (5e-4, 1000.0),
            Matter::Proca if p <= 10.0 => (1e-4, 200.0),
            Matter::Proca => (2e-5, 100.0),
        }
    }

    /// All stars the solver returns at p, in the paper's units; `f` times the planned step.
    fn stars(&self, p: f64, f: f64) -> Vec<Values> {
        let (dr, r_max) = self.step(p);
        let dr = dr * f;
        let found = match self.matter {
            // all stars of this central amplitude; if the family cannot be followed to its end, the first one
            Matter::Boson(pot) => {
                let o = SolveOptions { dr, r_max };
                BosonStar::solve_all(pot, p, o)
                    .inspect_err(|e| eprintln!("{}: not all stars at p = {p}: {e}", self.name))
                    .or_else(|_| BosonStar::solve(pot, p, o).map(|s| vec![s])).map(|v| v.iter().map(|s| boson(&self.name, s)).collect::<Vec<_>>())
            }
            Matter::Proca => ProcaStar::solve(p, ProcaOptions { dr, r_max }).map(|s| vec![proca(&self.name, &s)]),
        };
        match found {
            Ok(v) => v.iter().map(|v| self.scaled(v)).collect(),
            Err(e) => {
                eprintln!("{}: p = {p}: {e}", self.name);
                Vec::new()
            }
        }
    }

    fn scaled(&self, v: &Values) -> Values {
        let [c, w, m, q, r] = self.scale;
        let s = [c, w, m, q, r, r, r, r, r];
        std::array::from_fn(|i| v[i] * s[i])
    }

    fn units(&self, v: &Values) -> Values {
        std::array::from_fn(|i| self.printed[i].map_or(0.0, |(x, u)| (v[i] - x) / u))
    }

    fn distance(&self, v: &Values) -> f64 {
        self.units(v).iter().fold(0.0, |s, u| if u.is_nan() { f64::INFINITY } else { s.max(u.abs()) })
    }

    /// The star at p on the branch of `like`.
    fn near(&self, p: f64, f: f64, like: &Values) -> Option<Values> {
        let far = |v: &Values| [1, 2, 4].iter().map(|&i| (v[i] / like[i]).ln().powi(2)).sum::<f64>();
        self.stars(p, f).into_iter().min_by(|a, b| far(a).total_cmp(&far(b)))
    }

    /// Smallest largest difference near p: the star there and its p.
    fn refine(&self, mut p: f64, mut like: Values, mut width: f64) -> (f64, f64, Values) {
        let mut best = (f64::INFINITY, p, like);
        for _ in 0..14 {
            let mut x = Vec::new();
            let mut y: Vec<Values> = Vec::new();
            for k in -2..=2 {
                let q = p * (1.0 + 0.5 * width * k as f64);
                if let Some(v) = self.near(q, 1.0, &like) {
                    let d = self.distance(&v);
                    if d < best.0 {
                        best = (d, q, v);
                    }
                    x.push(0.5 * k as f64);
                    y.push(v);
                }
            }
            if x.len() < 3 {
                width *= 0.3;
                (p, like) = (best.1, best.2);
                continue;
            }
            // the values between the points by interpolation; its best place is where the next round begins
            let at = |t: f64| -> Values {
                let mut v = [0.0; 9];
                for a in 0..x.len() {
                    let w: f64 = (0..x.len()).filter(|&b| b != a).map(|b| (t - x[b]) / (x[a] - x[b])).product();
                    for i in 0..9 {
                        v[i] += w * y[a][i];
                    }
                }
                v
            };
            let (first, last) = (x[0], x[x.len() - 1]);
            let t = (0..=4000).map(|i| first + (last - first) * i as f64 / 4000.0).min_by(|a, b| self.distance(&at(*a)).total_cmp(&self.distance(&at(*b)))).unwrap();
            let q = p * (1.0 + width * t);
            if let Some(v) = self.near(q, 1.0, &like) {
                let d = self.distance(&v);
                if d < best.0 {
                    best = (d, q, v);
                }
            }
            // small enough: over the whole width nothing changes by a hundredth of a unit
            let (a, b) = (self.units(&at(first)), self.units(&at(last)));
            if (0..9).filter(|&i| self.printed[i].is_some()).all(|i| (a[i] - b[i]).abs() < 0.01) {
                break;
            }
            (p, like) = (best.1, best.2);
            if t.abs() < 0.9 {
                width *= 0.2;
            }
        }
        best
    }

    /// Starting places: the best three stars that differ clearly from each other.
    fn starts(&self, all: &[(f64, Values)]) -> Vec<(f64, Values)> {
        let mut order: Vec<usize> = (0..all.len()).collect();
        order.sort_by(|&a, &b| self.distance(&all[a].1).total_cmp(&self.distance(&all[b].1)));
        let mut out: Vec<(f64, Values)> = Vec::new();
        let near = |a: &(f64, Values), b: &(f64, Values)| (a.0 / b.0 - 1.0).abs() < 0.12 && (a.1[2] / b.1[2] - 1.0).abs() < 0.1 && (a.1[4] / b.1[4] - 1.0).abs() < 0.1;
        for i in order {
            if out.len() < 3 && !out.iter().any(|o| near(o, &all[i])) {
                out.push(all[i]);
            }
        }
        out
    }

    fn judge_line(&self, all: &[(f64, Values)]) {
        // for a family known only on a coarse grid, the values between its points (cubic in ln p) say where to begin
        let width = 2.0 * (self.range.1 / self.range.0).ln() / (self.points - 1) as f64;
        let dense = if all.len() > 100 { between(all) } else { all.to_vec() };
        let mut best = (f64::INFINITY, f64::NAN, [f64::NAN; 9]);
        for (p, v) in self.starts(&dense) {
            let w = if all.len() > 100 { 0.1 * width } else { width };
            let b = self.refine(p, v, w);
            eprintln!("{}: from p = {p:.6} (M = {:.5}): {:.3} units at {:.12}", self.name, v[2], b.0, b.1);
            if b.0 < best.0 {
                best = b;
            }
        }
        let (_, p, v) = best;
        let half = if p.is_finite() { self.near(p, 0.5, &v) } else { None };
        let u = self.units(&v);
        let h = half.map(|h| self.units(&h));
        for i in 0..9 {
            if let Some((x, unit)) = self.printed[i] {
                match h {
                    Some(h) => println!("{},{},{x},{unit:e},{:.10},{:.4},{:.4}", self.name, COLUMNS[i], v[i], u[i], h[i] - u[i]),
                    None => println!("{},{},{x},{unit:e},none,inf,inf", self.name, COLUMNS[i]),
                }
            }
        }
        println!("# {}: p = {p:.14}, all values {v:?}", self.name);
    }
}

fn between(all: &[(f64, Values)]) -> Vec<(f64, Values)> {
    let mut out = Vec::new();
    for w in all.windows(4) {
        let x: Vec<f64> = w.iter().map(|s| s.0.ln()).collect();
        for i in 0..50 {
            let t = x[1] + (x[2] - x[1]) * i as f64 / 50.0;
            let mut v = [0.0; 9];
            for a in 0..4 {
                let c: f64 = (0..4).filter(|&b| b != a).map(|b| (t - x[b]) / (x[a] - x[b])).product();
                for k in 0..9 {
                    v[k] += c * w[a].1[k];
                }
            }
            out.push((t.exp(), v));
        }
    }
    out
}

/// Within six units of a printed central amplitude c; f is the factor from the solver's.
fn about(c: f64, u: f64, f: f64) -> (f64, f64) {
    ((c - 6.0 * u) / f, (c + 6.0 * u) / f)
}

fn cases(group: &str) -> Vec<Case> {
    let none = [None; 9];
    let root8 = (8.0 * PI).sqrt();
    // arXiv:2602.16916 and 2201.06113: L = −∂Φ*∂Φ − V, so the solver's φ is √2 Φ and its σ₀ is √2 σ; Φ is in σ/√2, so φ in σ. Masses and radii
    // times Λμ, charges times (Λμ)², Λ = √(8π) σ. ω/μ in the first, ω/(Λμ) in the second.
    let thin = |name: String, s: f64, omega_scaled: bool, c: f64, printed: [Option<(f64, f64)>; 9]| {
        let l = root8 * s;
        Case {
            name,
            matter: Matter::Boson(Potential::Solitonic { sigma0: s * 2f64.sqrt() }),
            scale: [1.0 / s, if omega_scaled { 1.0 / l } else { 1.0 }, l, l * l, l],
            printed,
            range: about(c, 1e-3, 1.0 / s),
            points: 13,
        }
    };
    match group {
        "known" => {
            // stars compared before, to try the program: 1307.4812 Table II, solitonic I and massive I
            let mut a = none;
            (a[0], a[1], a[2], a[4]) = (Some((1.05, 1e-2)), Some((0.486840, 1e-6)), Some((1.847287, 1e-6)), Some((5.72982, 1e-5)));
            let mut soli = thin("known-solitonic-I".into(), 0.05, true, 1.05, a);
            soli.range = about(1.05, 1e-2, 20.0);
            let mut b = none;
            (b[0], b[1], b[2], b[4]) = (Some((0.094, 1e-3)), Some((0.826300, 1e-6)), Some((2.25721, 1e-5)), Some((15.6565, 1e-4)));
            let f = (4.0 * PI).sqrt();
            let massive = Case { name: "known-massive-I".into(), matter: Matter::Boson(Potential::SelfInteracting { lambda: 400.0 * PI }), scale: [f, 1.0, 1.0, 1.0, 1.0], printed: b, range: about(0.094, 1e-3, f), points: 13 };
            vec![soli, massive]
        }
        "known-proca" => {
            // 1709.06118 Table I, PS1
            let mut a = none;
            (a[1], a[2], a[3]) = (Some((0.8890, 1e-4)), Some((0.5666, 1e-4)), Some((0.4899, 1e-4)));
            vec![Case { name: "known-PS1".into(), matter: Matter::Proca, scale: [1.0; 5], printed: a, range: PROCA.0, points: PROCA.1 }]
        }
        "A1" => {
            // six significant digits, zeros at the end not printed
            let six = |x: f64| Some((x, 10f64.powi(x.log10().floor() as i32 - 5)));
            let rows: [(f64, f64, [f64; 4], f64, [f64; 4]); 8] = [
                (0.02, 1.024, [0.0487482, 4.49225, 12.6105, 5.88301], 1.01, [0.0481763, 4.9078, 14.2326, 6.77785]),
                (0.03, 1.046, [0.0730346, 2.96847, 8.46384, 3.86597], 1.021, [0.072292, 3.22218, 9.49867, 4.40639]),
                (0.04, 1.072, [0.0984092, 2.18077, 6.35245, 2.80268], 1.035, [0.0972689, 2.36775, 7.12873, 3.19483]),
                (0.05, 1.095, [0.124466, 1.71751, 5.14299, 2.18327], 1.052, [0.123197, 1.84796, 5.70489, 2.45223]),
                (0.06, 1.12, [0.152024, 1.39612, 4.3252, 1.74383], 1.069, [0.150687, 1.49697, 4.78683, 1.94754]),
                (0.07, 1.146, [0.181189, 1.16162, 3.75017, 1.41965], 1.086, [0.179869, 1.24347, 4.1536, 1.58122]),
                (0.08, 1.17, [0.211761, 0.987771, 3.34794, 1.18006], 1.11, [0.209622, 1.0536, 3.66713, 1.30689]),
                (0.09, 1.19, [0.243569, 0.856891, 3.07264, 1.00137], 1.13, [0.241885, 0.905948, 3.3342, 1.09354]),
            ];
            let star = |s: f64, which: &str, c: f64, v: [f64; 4]| {
                let mut p = none;
                (p[0], p[1], p[2], p[3], p[4]) = (Some((c, 1e-3)), six(v[0]), six(v[1]), six(v[3]), six(v[2]));
                thin(format!("A1-{s}-{which}"), s, false, c, p)
            };
            rows.iter().flat_map(|r| [star(r.0, "compact", r.1, r.2), star(r.0, "massive", r.3, r.4)]).collect()
        }
        "A2" => {
            // M̃, Ñ, R̃_M, R̃_N, ω̃ with the units of the last digits
            let rows = [
                ("0.03", 1.065, (0.0463, 1e-4), (0.01653, 1e-5), (1.507, 1e-3), (1.380, 1e-3), 2.129620346),
                ("0.06", 1.045, (0.1238, 1e-4), (0.0605, 1e-4), (2.0334, 1e-4), (1.8288, 1e-4), 1.545745909),
                ("0.12", 1.030, (0.3650, 1e-4), (0.2551, 1e-4), (3.0831, 1e-4), (2.8360, 1e-4), 1.066612350),
                ("0.18", 1.025, (0.7835, 1e-4), (0.7193, 1e-4), (4.2572, 1e-4), (3.9960, 1e-4), 0.790449025),
                ("0.22", 1.025, (1.0736, 1e-4), (1.1147, 1e-4), (4.9647, 1e-4), (4.7068, 1e-4), 0.685760351),
            ];
            rows.iter()
                .map(|&(n, c, m, q, rm, rn, w)| {
                    let mut p = none;
                    (p[0], p[1], p[2], p[3], p[4], p[6]) = (Some((c, 1e-3)), Some((w, 1e-6)), Some(m), Some(q), Some(rm), Some(rn));
                    thin(format!("A2-{n}"), 0.05, true, c, p)
                })
                .collect()
        }
        // arXiv:2303.17296: the solver's action; V = |Φ|² (1 − |Φ|²/α²)², α = 0.08, and V = |Φ|² + Λ |Φ|⁴, Λ = 400; R holds 98 % of the mass
        // A3c and B1c: the reading of its component equations, whose source is half that of its action, so the solver's φ is Φ/√2 (not blind, see the plan)
        "A3" | "B1" | "A3c" | "B1c" => {
            let half = group.ends_with('c');
            let f = if half { 2f64.sqrt() } else { 1.0 };
            let (matter, rows) = if group.starts_with("A3") {
                let pot = Potential::Solitonic { sigma0: 0.08 * 2f64.sqrt() / f };
                (pot, [("SBS1", (0.0827, 1e-4), (1.7531, 1e-4), 11.5430, 0.25827), ("SBS2", (0.0827, 1e-4), (4.220, 1e-3), 16.6520, 0.17255), ("SBS3", (0.0850, 1e-4), (5.655, 1e-3), 17.6470, 0.13967)])
            } else {
                let pot = Potential::SelfInteracting { lambda: 800.0 * f * f };
                (pot, [("LBS1", (0.03045, 1e-5), (1.6321, 1e-4), 16.1577, 0.88124), ("LBS2", (0.03457, 1e-5), (1.7356, 1e-4), 14.9648, 0.86410), ("LBS3", (0.04582, 1e-5), (1.8368, 1e-4), 12.4524, 0.82786)])
            };
            rows.iter()
                .map(|&(n, c, m, r, w)| {
                    let mut p = none;
                    (p[0], p[1], p[2], p[5]) = (Some(c), Some((w, 1e-5)), Some(m), Some((r, 1e-4)));
                    Case { name: format!("{group}-{n}"), matter: Matter::Boson(matter), scale: [f, 1.0, 1.0, 1.0, 1.0], printed: p, range: about(c.0, c.1, f), points: 13 }
                })
                .collect()
        }
        // arXiv:2506.06442: V = |Φ|² + ½ λ |Φ|⁴, λ = 4πΛ, the solver's action; ω is the input; the printed radius is the isotropic one of R99
        "B2" => {
            let rows = [("I", 20.0, 0.90, 12.664, 0.968), ("II", 125.0, 0.90, 21.658, 1.659), ("VII", 0.0, 0.98, 26.942, 0.335)];
            rows.iter()
                .map(|&(n, l, w, r, m)| {
                    let pot = if l > 0.0 { Potential::SelfInteracting { lambda: 4.0 * PI * l } } else { Potential::Mini };
                    let mut p = none;
                    (p[1], p[2], p[7]) = (Some((w, EXACT)), Some((m, 1e-3)), Some((r, 1e-3)));
                    Case { name: format!("B2-{n}"), matter: Matter::Boson(pot), scale: [1.0; 5], printed: p, range: (0.003, 0.15), points: 40 }
                })
                .collect()
        }
        // arXiv:2006.11083, the table of 28 solutions
        "C1" => {
            let rows = [
                (0.99905, 0.13241, 184.41730),
                (0.99533, 0.29076, 82.69550),
                (0.98521, 0.50501, 45.63673),
                (0.97234, 0.66911, 32.57765),
                (0.95082, 0.84407, 23.40301),
                (0.91875, 0.99050, 16.95510),
                (0.90080, 1.03397, 14.67271),
                (0.89564, 1.04227, 14.11078),
                (0.86457, 1.05538, 11.27512),
                (0.85144, 1.04100, 10.25753),
                (0.84146, 1.02034, 9.51483),
                (0.82793, 0.97287, 8.49397),
                (0.82067, 0.93003, 7.87919),
                (0.81582, 0.88133, 7.34898),
                (0.81426, 0.78899, 6.62957),
                (0.81931, 0.71867, 6.25762),
                (0.82549, 0.67444, 6.09488),
                (0.83613, 0.62290, 5.98784),
                (0.84343, 0.59612, 5.97916),
                (0.85737, 0.55596, 6.06367),
                (0.86964, 0.52909, 6.24049),
                (0.87750, 0.51537, 6.41172),
                (0.89134, 0.49865, 6.86960),
                (0.89969, 0.49611, 7.31668),
                (0.90590, 0.51336, 7.99704),
                (0.90236, 0.54805, 8.25666),
                (0.89293, 0.57683, 8.00467),
                (0.88805, 0.57290, 7.65207),
            ];
            rows.iter()
                .enumerate()
                .map(|(i, &(w, m, r))| {
                    let mut p = none;
                    (p[1], p[2], p[4]) = (Some((w, 1e-5)), Some((m, 1e-5)), Some((r, 1e-5)));
                    Case { name: format!("C1-{}", i + 1), matter: Matter::Proca, scale: [1.0; 5], printed: p, range: PROCA.0, points: PROCA.1 }
                })
                .collect()
        }
        // stars 1 and 2 of C1 again, which lie below the planned range of central potentials (not blind, see the plan)
        "C1c" => {
            let mut two = cases("C1");
            two.truncate(2);
            two.iter_mut().for_each(|c| (c.name, c.range, c.points) = (c.name.replace("C1", "C1c"), (1e-5, 1e-3), 120));
            two
        }
        // arXiv:2109.12345, Table 1, γ = 0: 8πG = κ = 0.1 there, 8π here, so their potential is √(8π/κ) times the solver's; a₀(0) is the input
        "C2" => {
            let mut p = none;
            (p[0], p[1], p[8]) = (Some((5.0, EXACT)), Some((0.8900, 1e-4)), Some((0.017, 1e-3)));
            vec![Case { name: "C2-star".into(), matter: Matter::Proca, scale: [(80.0 * PI).sqrt(), 1.0, 1.0, 1.0, 1.0], printed: p, range: PROCA.0, points: PROCA.1 }]
        }
        _ => panic!("unknown group {group}"),
    }
}

/// Range of the Proca stars' central potential and number of places on it.
const PROCA: ((f64, f64), usize) = ((2e-4, 300.0), 280);

fn grid(c: &Case) -> Vec<(f64, Values)> {
    let step = (c.range.1 / c.range.0).ln() / (c.points - 1) as f64;
    let coarse = if matches!(c.matter, Matter::Proca) { 2.0 } else { 1.0 };
    (0..c.points)
        .flat_map(|i| {
            let p = c.range.0 * (step * i as f64).exp();
            c.stars(p, coarse).into_iter().map(move |v| (p, v))
        })
        .collect()
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args[0] == "list" {
        cases(&args[1]).iter().for_each(|c| println!("{}", c.name));
        return;
    }
    if args[0] == "family" {
        // family GROUP STAR FROM TO NUMBER: all stars at equally spaced central amplitudes, in the paper's units
        let c = cases(&args[1]).into_iter().find(|c| c.name == args[2]).expect("no such star");
        let v: Vec<f64> = args[3..6].iter().map(|x| x.parse().unwrap()).collect();
        println!("{}", COLUMNS.join(","));
        for i in 0..v[2] as usize {
            for s in c.stars((v[0] + (v[1] - v[0]) * i as f64 / (v[2] - 1.0)) / c.scale[0], 1.0) {
                println!("{}", s.iter().map(|x| format!("{x:.10}")).collect::<Vec<_>>().join(","));
            }
        }
        return;
    }
    let group = cases(&args[0]);
    println!("star,quantity,printed,unit,ours,difference,half_step");
    // the Proca stars are one family: its grid is computed once, without the scales of a paper, and kept for the other groups
    let family = std::env::var("PROCA_FAMILY").ok();
    let mut proca: Vec<(f64, Values)> = Vec::new();
    if matches!(group[0].matter, Matter::Proca) {
        let file = family.expect("PROCA_FAMILY must name a file");
        if let Ok(text) = std::fs::read_to_string(&file) {
            for l in text.lines() {
                let v: Vec<f64> = l.split(',').map(|x| x.parse().unwrap()).collect();
                proca.push((v[0], std::array::from_fn(|i| v[i + 1])));
            }
        } else {
            let plain = Case { scale: [1.0; 5], name: "Proca family".into(), ..group[0].clone() };
            proca = grid(&plain);
            let text: String = proca.iter().map(|(p, v)| format!("{p:e},{}\n", v.iter().map(|x| format!("{x:e}")).collect::<Vec<_>>().join(","))).collect();
            std::fs::write(&file, text).unwrap();
        }
    }
    for c in group.iter().filter(|c| args.get(1).is_none_or(|n| *n == c.name)) {
        let all: Vec<(f64, Values)> = if proca.is_empty() { grid(c) } else { proca.iter().map(|(p, v)| (*p, c.scaled(v))).collect() };
        eprintln!("{}: {} stars to begin with", c.name, all.len());
        c.judge_line(&all);
    }
    println!("# returned,{},no_solution,{}", RETURNED.get(), WRONG.get());
}
