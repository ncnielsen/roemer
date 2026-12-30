//! Published boson and Proca stars that are known only by rounded numbers: the solver's star that comes nearest to all of them at once;
//! used by `verification/blind-checks-0.15`.
//!
//! A family of equilibrium stars has one parameter, its central amplitude p. The largest difference over the printed quantities, in units of
//! each one's last printed digit, is minimised over p: first on a grid, then around the three best local minima. No printed number is singled
//! out as an exact input. Usage: blind_stars NAME [LOWEST HIGHEST]
//! With the two numbers the central amplitudes between them are searched, in steps of the same size, and with the finest radial step from the start.
use roemer_core::fields::complex_scalar::Potential;
use roemer_core::fields::proca::star::{ProcaStar, SolveOptions as ProcaOptions};
use roemer_core::initial_data::boson_star::{BosonStar, SolveOptions};
use std::f64::consts::PI;

const NAMES: [&str; 4] = ["omega", "M", "Q", "R99"];

/// What the stars are made of; the factor turns the solver's central amplitude into the paper's.
#[derive(Clone, Copy)]
enum Matter {
    Boson(Potential, f64),
    Proca,
}

struct Case {
    matter: Matter,
    /// Factors from the solver's ω and from its M and R99 to the paper's.
    scale: (f64, f64),
    /// Printed central amplitude and its last unit, if printed.
    centre: Option<(f64, f64)>,
    /// Printed ω, M, Q, R99 with the unit of the last digit.
    printed: [Option<(f64, f64)>; 4],
    /// Range of the solver's central amplitude, number of grid points, radial step.
    range: (f64, f64),
    points: usize,
    dr: f64,
}

fn case(name: &str) -> Case {
    // arXiv:1307.4812 (T = ∂Φ*∂Φ + c.c.): the solver's φ is √2 times its Φ. Mini: φ̃ = √(4π)Φ. Massive: φ̃ = 2√(2π)Φ, λ = 8πμ²λ̃, which is
    // half as large for φ. Solitonic: Φ = σ₀φ̃/√2, σ₀ is √2 times larger for φ, ω = √(8π)σ₀ω̃ and M = M̃/(√(8π)σ₀).
    let mini = Matter::Boson(Potential::Mini, (2.0 * PI).sqrt());
    let massive = Matter::Boson(Potential::SelfInteracting { lambda: 400.0 * PI }, (4.0 * PI).sqrt());
    let s0 = 0.05;
    let soli = Matter::Boson(Potential::Solitonic { sigma0: s0 * 2f64.sqrt() }, 1.0 / s0);
    let sc = (8.0 * PI).sqrt() * s0;
    let near = |c: f64, u: f64, f: f64| ((c - 6.0 * u) / f, (c + 6.0 * u) / f);
    let macedo = |m: Matter, f: f64, scale, c: f64, cu: f64, w: f64, mass: (f64, f64), r: Option<(f64, f64)>| Case {
        matter: m,
        scale,
        centre: Some((c, cu)),
        printed: [Some((w, 1e-6)), Some(mass), None, r],
        range: near(c, cu, f),
        points: 61,
        dr: 1e-3,
    };
    let compact = |m: Matter, w: f64, mass: f64, q: f64, range, dr| Case { matter: m, scale: (1.0, 1.0), centre: None, printed: [Some((w, 1e-4)), Some((mass, 1e-4)), Some((q, 1e-4)), None], range, points: 160, dr };
    // these stars were chosen by a round frequency, which is therefore exact: its unit is made so small that nothing can be gained by moving it
    let sanchis = |w: f64, mass: f64, q: f64, c: f64| Case {
        matter: Matter::Proca,
        scale: (1.0, 1.0),
        centre: Some((c, 1e-4)),
        printed: [Some((w, 1e-6)), Some((mass, 1e-3)), Some((q, 1e-3)), None],
        range: near(c, 1e-4, (4.0 * PI).sqrt()),
        points: 61,
        dr: 1e-3,
    };
    let f2 = (2.0 * PI).sqrt();
    let f4 = (4.0 * PI).sqrt();
    match name {
        // known cases, to try the program
        "known-mini-I" => macedo(mini, f2, (1.0, 1.0), 0.1916, 1e-4, 0.853087, (0.63300, 1e-5), Some((7.86149, 1e-5))),
        "known-PS1" => sanchis(0.95, 0.849, 0.864, 0.0214),
        "known-spiral" => Case { printed: [Some((0.90, 1e-2)), Some((0.496, 1e-3)), Some((0.412, 1e-3)), None], ..compact(Matter::Proca, 0.0, 0.0, 0.0, (0.1, 30.0), 1e-4) },
        // 1307.4812, Table II
        "mini-II" => macedo(mini, f2, (1.0, 1.0), 0.4101, 1e-4, 0.773453, (0.53421, 1e-5), None),
        "massive-I" => macedo(massive, f4, (1.0, 1.0), 0.094, 1e-3, 0.826300, (2.25721, 1e-5), Some((15.6565, 1e-4))),
        "massive-II" => macedo(massive, f4, (1.0, 1.0), 0.155, 1e-3, 0.795451, (1.92839, 1e-5), Some((11.3739, 1e-4))),
        "solitonic-I" => macedo(soli, 1.0 / s0, (1.0 / sc, sc), 1.05, 1e-2, 0.486840, (1.847287, 1e-6), Some((5.72982, 1e-5))),
        "solitonic-II" => macedo(soli, 1.0 / s0, (1.0 / sc, sc), 1.10, 1e-2, 0.493162, (1.698627, 1e-6), Some((5.08654, 1e-5))),
        // 1709.06118, Table I: only ω, M, Q are printed
        "compact-BS1" => compact(mini, 0.8397, 0.3800, 0.3274, (0.1, 3.0), 1e-4),
        "compact-BS2" => compact(mini, 0.8402, 0.3767, 0.3235, (0.1, 3.0), 1e-4),
        "compact-BS3" => compact(mini, 0.8417, 0.3745, 0.3209, (0.1, 3.0), 1e-4),
        "compact-PS1" => compact(Matter::Proca, 0.8890, 0.5666, 0.4899, (0.1, 30.0), 1e-4),
        "compact-PS2" => compact(Matter::Proca, 0.8911, 0.5621, 0.4849, (0.1, 30.0), 1e-4),
        "compact-PS3" => compact(Matter::Proca, 0.8914, 0.5636, 0.4866, (0.1, 30.0), 1e-4),
        // 1806.07779, Table I
        "PS00" => sanchis(0.98, 0.580, 0.584, 0.0046),
        "PS0" => sanchis(0.97, 0.693, 0.702, 0.0087),
        _ => panic!("unknown star {name}"),
    }
}

impl Case {
    /// The paper's central amplitude, ω, M, Q, R99 of the star of central amplitude `p`; None if the solver finds none.
    fn star(&self, p: f64, dr: f64) -> Option<[f64; 5]> {
        let (c, w, m, q, r) = match self.matter {
            Matter::Boson(pot, f) => {
                let s = BosonStar::solve(pot, p, SolveOptions { dr, r_max: 400.0 }).ok()?;
                (p * f, s.omega, s.mass, s.number, s.r99)
            }
            Matter::Proca => {
                let s = ProcaStar::solve(p, ProcaOptions { dr, r_max: 400.0 }).ok()?;
                (p * (4.0 * PI).sqrt(), s.omega, s.mass, s.charge, s.r99)
            }
        };
        let v = [c, w * self.scale.0, m * self.scale.1, q, r * self.scale.1];
        v.iter().all(|x| x.is_finite()).then_some(v)
    }

    fn units(&self, v: &[f64; 5]) -> [f64; 5] {
        let d = |x: f64, p: Option<(f64, f64)>| p.map_or(0.0, |(p, u)| (x - p) / u);
        [d(v[0], self.centre), d(v[1], self.printed[0]), d(v[2], self.printed[1]), d(v[3], self.printed[2]), d(v[4], self.printed[3])]
    }

    fn distance(&self, p: f64, dr: f64) -> f64 {
        self.star(p, dr).map_or(f64::INFINITY, |v| self.units(&v).iter().fold(0.0, |a, b| a.max(b.abs())))
    }
}

fn main() {
    let name = std::env::args().nth(1).expect("usage: blind_stars NAME");
    let mut c = case(&name);
    let mut dr_grid = 1e-3;
    if let (Some(low), Some(high)) = (std::env::args().nth(2), std::env::args().nth(3)) {
        let step = (c.range.1 / c.range.0).ln() / (c.points - 1) as f64;
        c.range = (low.parse().expect("a number"), high.parse().expect("a number"));
        c.points = ((c.range.1 / c.range.0).ln() / step).ceil() as usize + 1;
        dr_grid = c.dr;
    }
    let step = (c.range.1 / c.range.0).ln() / (c.points - 1) as f64;
    let p: Vec<f64> = (0..c.points).map(|i| c.range.0 * (step * i as f64).exp()).collect();
    let d: Vec<f64> = p.iter().map(|&p| c.distance(p, dr_grid)).collect();
    eprintln!("grid: {} of {} stars found", d.iter().filter(|d| d.is_finite()).count(), d.len());
    let at = |i: usize| d.get(i).copied().unwrap_or(f64::INFINITY);
    let mut minima: Vec<usize> = (0..d.len()).filter(|&i| d[i].is_finite() && d[i] <= at(i.wrapping_sub(1)) && d[i] <= at(i + 1)).collect();
    minima.sort_by(|&a, &b| d[a].total_cmp(&d[b]));
    let mut best = (f64::INFINITY, f64::NAN);
    for &i in minima.iter().take(3) {
        let (mut centre, mut width) = (p[i], 1.5 * step);
        let mut here = (f64::INFINITY, centre);
        // the ultra-compact stars take ten times as many steps and are printed to four digits only
        let (rounds, side) = if c.dr < 1e-3 { (8, 3) } else { (12, 5) };
        for _ in 0..rounds {
            for k in -side..=side {
                let q = centre * (width * k as f64 / side as f64).exp();
                let e = c.distance(q, c.dr);
                if e < here.0 {
                    here = (e, q);
                }
            }
            centre = here.1;
            width *= if c.dr < 1e-3 { 0.4 } else { 0.3 };
        }
        eprintln!("minimum near {:.6}: {:.3} units at {:.12}", p[i], here.0, here.1);
        if here.0 < best.0 {
            best = here;
        }
    }
    println!("star,quantity,printed,ours,units,units_half_step");
    let (Some(v), Some(h)) = (c.star(best.1, c.dr), c.star(best.1, 0.5 * c.dr)) else {
        println!("{name},none,0,0,inf,inf");
        return;
    };
    let (u, uh) = (c.units(&v), c.units(&h));
    if let Some((x, _)) = c.centre {
        println!("{name},centre,{x},{:.9},{:.4},{:.4}", v[0], u[0], uh[0]);
    }
    for k in 0..4 {
        if let Some((x, _)) = c.printed[k] {
            println!("{name},{},{x},{:.9},{:.4},{:.4}", NAMES[k], v[k + 1], u[k + 1], uh[k + 1]);
        }
    }
    println!("# R99 = {:.6}, solver's central amplitude {:.12}", v[4], best.1);
}
