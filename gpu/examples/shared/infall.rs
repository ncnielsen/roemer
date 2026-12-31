//! Gas with a radial magnetic field falling into a black hole (Mösta et al. 2014, arXiv:1304.5544, Sec. 5.7): the start data and the measure of check 4
//! of `verification/new-checks-0.16b`, for `new_checks_flow.rs` and `tests/published_comparisons.rs`.
//!
//! The line on which the vector potential of a radial field is singular (x = y = 0, z < 0) leaves the box at z = −1.1M, inside the region that is held at
//! the atmosphere (r < 1.5M).
use rayon::prelude::*;
use roemer_core::convergence::{michel_adm, Michel, MICHEL_EXCISION};
use roemer_core::hydro::{
    eos::GammaLaw,
    fluid_options::FluidOptions,
    fluid_scheme::Reconstruction,
    fluid_tree::FluidTree,
    mhd::{MhdParams, OuterPotential},
};
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::spacetime::z4c::Z4cParams;
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// The side of the plan's box; it reaches from z = −1.1M to 9.9M.
pub const SIDE: f64 = 11.0;

/// The flow in a box of `side`, whose lower face lies at z = −1.1M.
pub struct Infall {
    pub fluid: FluidTree,
    /// The step, a quarter of the spacing or a little less, and how many of them make one output.
    pub dt: f64,
    pub per_output: usize,
    b0: f64,
    /// The exact density at every cell outside the horizon and inside the box; NaN elsewhere.
    exact: Vec<f64>,
}

/// What is measured outside the horizon: the largest relative error of the density and the radius it is at, the mean one, and the largest relative
/// error of the field.
pub struct Errors {
    pub worst: f64,
    pub at: f64,
    pub mean: f64,
    pub field: f64,
}

fn radius(x: [f64; 3]) -> f64 {
    (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
}

/// √γ B^i = B0 x^i/r³: A_φ = B0 (1 − z/r), A = A_φ ∇φ = B0 (−y, x, 0)/(r (r + z)).
fn potential(b0: f64, x: [f64; 3]) -> [f64; 3] {
    let r = radius(x);
    let d = (r * (r + x[2])).max(1e-6);
    [-b0 * x[1] / d, b0 * x[0] / d, 0.0]
}

impl Infall {
    /// With the field strength `b0`, `cells` along each side, and an output every `every` M.
    pub fn new(b0: f64, side: f64, cells: usize, every: f64) -> Self {
        let centre = [0.0, 0.0, 0.5 * side - 1.1];
        let h = side / cells as f64;
        // sonic radius 8M, Γ = 4/3, accretion rate 4π (their 12.57): density 1/16 at the sonic point
        let flow = Michel::new(1.0, 4.0 / 3.0, 8.0, 1.0 / 16.0);
        let options = FluidOptions::new(GammaLaw { gamma: flow.gamma }, 1e-10).with_reconstruction(Reconstruction::Mc);
        // the box's points are the cells' corners; two layers of cells outside the measured box hold the exact flow
        let mut n = cells + 1 + 4;
        n += (5 - n % 4) % 4;
        let mut tree = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), centre)]]).expect("a valid tree");
        tree.fill_from_adm(michel_adm);
        let prim = |x: [f64; 3]| if radius(x) < MICHEL_EXCISION { [1e-10, 0.0, 0.0, 0.0, 1e-14] } else { flow.prim(x) };
        let mut f = FluidTree::new(tree, options, prim, Z4cParams::default(), 0.1, true).expect("the fluid");
        f.set_excision(10.0, MICHEL_EXCISION, [0.0; 3]);
        let per_output = (every / (0.25 * h)).ceil() as usize;
        let dt = every / per_output as f64;
        if b0 > 0.0 {
            // the limits of a run file's default; the outer layers of the potential held, as the flow's are
            let params = MhdParams { k_cold: flow.k, outer: OuterPotential::Fixed, ..MhdParams::new(1.5 / dt) };
            f.enable_mhd(params, |x, _| potential(b0, x)).expect("the field");
        }
        let fl = &f.fluids[0][0];
        let exact = (0..fl.q.len())
            .into_par_iter()
            .map(|q| {
                let x = fl.centre_of(q);
                let r = radius(x);
                if r < 2.0 || (0..3).any(|a| (x[a] - centre[a]).abs() > 0.5 * side) { f64::NAN } else { flow.rho(r) }
            })
            .collect();
        Self { fluid: f, dt, per_output, b0, exact }
    }

    pub fn errors(&self) -> Errors {
        let fl = &self.fluid.fluids[0][0];
        let mut e = Errors { worst: 0.0, at: 0.0, mean: 0.0, field: 0.0 };
        let mut cells = 0usize;
        for (q, exact) in self.exact.iter().enumerate().filter(|(_, v)| !v.is_nan()) {
            let x = fl.centre_of(q);
            let r = radius(x);
            let here = (fl.q[q][0] / exact - 1.0).abs();
            if here > e.worst || !here.is_finite() {
                (e.worst, e.at) = (here, r);
            }
            (e.mean, cells) = (e.mean + here, cells + 1);
            if self.b0 > 0.0 {
                // √γ = (1 + 2/r)^½ in Kerr–Schild coordinates
                let strength = self.b0 / (r * r * (1.0 + 2.0 / r).sqrt());
                let b = fl.bc[q];
                e.field = e.field.max((0..3).map(|a| (b[a] - strength * x[a] / r).powi(2)).sum::<f64>().sqrt() / strength);
            }
        }
        e.mean /= cells as f64;
        e
    }
}
