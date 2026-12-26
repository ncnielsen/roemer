//! Check 4 of `verification/new-checks-0.16b`: gas with a radial magnetic field falling into a black hole (Mösta et al. 2014, arXiv:1304.5544,
//! Sec. 5.7). Prints the largest error of the density outside the horizon; judges nothing (that is `judge.py`).
//!
//!     new_checks_flow B0 CELLS T_END EVERY [processor]
//!
//! A box of 11M a side with CELLS cells along each (100: 0.11M, 150: 0.0733M), from z = −1.1M to 9.9M, so that the line on which the vector
//! potential of a radial field is singular (x = y = 0, z < 0) leaves the box inside the region that is held at the atmosphere (r < 1.5M).
use numerical_relativity::convergence::{michel_adm, Michel, MICHEL_EXCISION};
use numerical_relativity::hydro::{
    eos::GammaLaw,
    fluid_options::FluidOptions,
    fluid_scheme::Reconstruction,
    fluid_tree::FluidTree,
    mhd::{MhdParams, OuterPotential},
};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::GpuFluidTree;
use rayon::prelude::*;

const SIDE: f64 = 11.0;
const CENTRE: [f64; 3] = [0.0, 0.0, 4.4];

fn radius(x: [f64; 3]) -> f64 {
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}

/// √γ B^i = B0 x^i/r³: A_φ = B0 (1 − z/r), A = A_φ ∇φ = B0 (−y, x, 0)/(r (r + z)).
fn potential(b0: f64, x: [f64; 3]) -> [f64; 3] {
    let r = radius(x);
    let d = (r * (r + x[2])).max(1e-6);
    [-b0 * x[1] / d, b0 * x[0] / d, 0.0]
}

/// The exact density at every cell outside the horizon and inside the measured box; NaN elsewhere.
fn exact_density(f: &FluidTree, flow: &Michel) -> Vec<f64> {
    let fl = &f.fluids[0][0];
    let half = 0.5 * SIDE;
    (0..fl.q.len())
        .into_par_iter()
        .map(|q| {
            let x = fl.centre_of(q);
            let r = radius(x);
            if r < 2.0 || (0..3).any(|a| (x[a] - CENTRE[a]).abs() > half) {
                f64::NAN
            } else {
                flow.rho(r)
            }
        })
        .collect()
}

fn row(f: &FluidTree, exact: &[f64], b0: f64, t: f64) {
    let fl = &f.fluids[0][0];
    let (mut worst, mut place, mut sum, mut cells, mut field) = (0.0f64, 0.0, 0.0, 0usize, 0.0f64);
    for q in 0..fl.q.len() {
        let x = fl.centre_of(q);
        let r = radius(x);
        if exact[q].is_nan() {
            continue;
        }
        let e = (fl.q[q][0] / exact[q] - 1.0).abs();
        if e > worst || !e.is_finite() {
            (worst, place) = (e, r);
        }
        (sum, cells) = (sum + e, cells + 1);
        if b0 > 0.0 {
            // √γ = (1 + 2/r)^½ in Kerr–Schild coordinates
            let strength = b0 / (r * r * (1.0 + 2.0 / r).sqrt());
            let b = fl.bc[q];
            field = field.max(
                (0..3)
                    .map(|a| (b[a] - strength * x[a] / r).powi(2))
                    .sum::<f64>()
                    .sqrt()
                    / strength,
            );
        }
    }
    println!(
        "{t},{worst:.8e},{place:.4},{:.8e},{field:.8e},{}",
        sum / cells as f64,
        f.strong_field_resets()
    );
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    assert!(
        a.len() >= 4,
        "see the head of gpu/examples/new_checks_flow.rs"
    );
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    let (b0, cells, t_end, every) = (number(0), number(1) as usize, number(2), number(3));
    let h = SIDE / cells as f64;
    // sonic radius 8M, Γ = 4/3, accretion rate 4π (their 12.57): density 1/16 at the sonic point
    let flow = Michel::new(1.0, 4.0 / 3.0, 8.0, 1.0 / 16.0);
    let options = FluidOptions::new(GammaLaw { gamma: flow.gamma }, 1e-10)
        .with_reconstruction(Reconstruction::Mc);
    // the box's points are the cells' corners; two layers of cells outside the measured box hold the exact flow
    let mut n = cells + 1 + 4;
    n += (5 - n % 4) % 4;
    let mut tree = RefinedTree::new(vec![vec![(
        Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld),
        CENTRE,
    )]])
    .expect("a valid tree");
    tree.fill_from_adm(michel_adm);
    let prim = |x: [f64; 3]| {
        if radius(x) < MICHEL_EXCISION {
            [1e-10, 0.0, 0.0, 0.0, 1e-14]
        } else {
            flow.prim(x)
        }
    };
    let mut f =
        FluidTree::new(tree, options, prim, Z4cParams::default(), 0.1, true).expect("the fluid");
    f.set_excision(10.0, MICHEL_EXCISION, [0.0; 3]);
    let per_row = (every / (0.25 * h)).ceil() as usize;
    let dt = every / per_row as f64;
    if b0 > 0.0 {
        // the limits of a run file's default; the outer layers of the potential held, as the flow's are
        let params = MhdParams {
            k_cold: flow.k,
            outer: OuterPotential::Fixed,
            ..MhdParams::new(1.5 / dt)
        };
        f.enable_mhd(params, |x, _| potential(b0, x))
            .expect("the field");
    }
    println!("t,max_error,at_r,mean_error,max_field_error,resets");
    let exact = exact_density(&f, &flow);
    row(&f, &exact, b0, 0.0);
    let mut card = if a.get(4).is_some_and(|s| s == "processor") {
        None
    } else {
        Some(GpuFluidTree::new(&f).expect("a graphics card"))
    };
    for k in 1..=(t_end / every).round() as usize {
        for s in 0..per_row {
            let r = match &mut card {
                Some(g) => g.step(dt).map_err(|e| e.to_string()),
                None => f.step(dt).map_err(|e| e.to_string()),
            };
            if let Err(e) = r {
                println!(
                    "# stopped at t = {}: {}",
                    ((k - 1) * per_row + s) as f64 * dt,
                    e.replace('\n', " ")
                );
                return;
            }
        }
        if let Some(g) = &card {
            g.download_into(&mut f).expect("the state");
        }
        row(&f, &exact, b0, k as f64 * every);
    }
}
