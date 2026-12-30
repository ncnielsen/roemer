//! The wave of `verification/outer-distance` (PLAN.md there): the linear quadrupole wave regular at the origin (Teukolsky 1982) leaves nested
//! boxes about it, and Ψ₄ is read on a sphere in the finest one. Its gauge moves as in an ordinary run.
//!
//!     outer_distance_wave KIND LEVELS TAU T_END OUT.csv
//!
//! KIND: rate, sommerfeld or cubed; LEVELS: boxes of 25³ points, the finest of half-width 4; TAU: the wave's width. OUT.csv: t and Ψ₄ (real and
//! imaginary part) at every node of the sphere, once a coarsest time step; its last line is `end` once the run is complete.

use roemer_core::analysis::psi4::sample_psi4;
use roemer_core::analysis::sphere::SphereQuadrature;
use roemer_core::cce::analytic::teukolsky_metric;
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::spacetime::z4c::{Gauge, Shift, Z4cParams};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::io::Write;

const AMPLITUDE: f64 = 1e-6;
const POINTS: usize = 25;
/// Of the finest box.
const HALF: f64 = 4.0;
/// Six cells of the finest box inside its face.
const RADIUS: f64 = 2.0;
const COURANT: f64 = 0.5;
/// The damping of the shift. Times the coarsest time step it has to be at most 2, as in run files.
const ETA: f64 = 0.5;

/// The metric about a centre that is on no point of any box (the formula is 0/0 there).
fn metric(tau: f64, t: f64, x: [f64; 3], h: f64) -> [f64; 6] {
    teukolsky_metric(AMPLITUDE, tau, t, x.map(|v| v + 0.5 * h), true).0
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [kind, levels, tau, t_end, out] = a.as_slice() else { return Err("usage: outer_distance_wave KIND LEVELS TAU T_END OUT.csv".into()) };
    let edge = match kind.as_str() {
        "rate" => Some(1.0),
        "sommerfeld" => None,
        "cubed" => Some(3.0),
        k => return Err(format!("{k}: use rate, sommerfeld or cubed").into()),
    };
    let (levels, tau, t_end): (usize, f64, f64) = (levels.parse()?, tau.parse()?, t_end.parse()?);
    let fine = 2.0 * HALF / (POINTS - 1) as f64;
    let boxes = (0..levels).rev().map(|l| vec![(Z4cGrid::new(POINTS, fine * (1u64 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
    let mut tree = RefinedTree::new(boxes)?;
    tree.levels[0][0].grid.set_radpower(edge);
    tree.fill_from_adm(|x| {
        // K_ij = −½ ∂_t h_ij by differences of eighth order
        let (e, mut k) = (1e-3, [0.0; 6]);
        for (j, c) in [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0].iter().enumerate() {
            let s = (j + 1) as f64 * e;
            let (p, m) = (metric(tau, s, x, fine), metric(tau, -s, x, fine));
            (0..6).for_each(|i| k[i] -= 0.5 * c * (p[i] - m[i]) / e);
        }
        (metric(tau, 0.0, x, fine), k, 1.0, [0.0; 3])
    });
    let sphere = SphereQuadrature::new(RADIUS, 12);
    let dt = COURANT * fine * (1u64 << (levels - 1)) as f64;
    if ETA * dt > 2.0 {
        return Err(format!("eta times the coarsest time step is {}: at most 2, or the shift is unstable", ETA * dt).into());
    }
    let mut file = std::io::BufWriter::new(std::fs::File::create(out)?);
    let params = Z4cParams::default().with_gauge(Gauge { shift: Shift::gamma_driver(ETA), ..Gauge::default() });
    loop {
        let g = &tree.levels[levels - 1][0].grid;
        let psi4 = sample_psi4(&g.weyl_fields(), g.metric_fields(), g.n(), g.h(), &sphere);
        if psi4.iter().flatten().any(|v| !v.is_finite()) {
            return Err(format!("no finite value of the wave any more at time {}", tree.t).into());
        }
        write!(file, "{:?}", tree.t)?;
        psi4.iter().flatten().try_for_each(|v| write!(file, ",{v:e}"))?;
        writeln!(file)?;
        if tree.t > t_end - 0.5 * dt {
            break;
        }
        tree.step(dt, &params, 0.1);
    }
    writeln!(file, "end")?;
    Ok(())
}
