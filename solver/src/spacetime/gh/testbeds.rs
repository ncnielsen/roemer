//! The Apples-with-Apples testbeds (Alcubierre et al. 2004, CQG 21, 589, gr-qc/0305023) for the GH system:
//! robust stability, the linear wave and the gauge wave, on the periodic channel of [`crate::spacetime::testbeds`] (50ρ points
//! along x, dx = 1/(50ρ), one point across), with the paper's Courant factors (dt = dx/2 for robust stability,
//! dx/4 otherwise). The gauge source is H_a = 0: the gauge wave is flat space in harmonic coordinates and the
//! linear wave is harmonic to first order in its amplitude, so the GH system with H = 0 evolves both in their
//! own coordinates and the exact solutions are known at every time.

use super::data::{self, GaugeWave, LinearWave, Spacetime};
use super::equations::{GhParams, G};
use super::grid::GhGrid;

/// A testbed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GhTestbed {
    /// Flat space plus noise 10⁻¹⁰/ρ² on ψ and Q.
    RobustStability,
    /// The linear wave, amplitude 10⁻⁸.
    LinearWave,
    /// The gauge wave of amplitude A (0.01 or 0.1 in the paper).
    GaugeWave { amplitude: f64 },
}

/// One row: the error against the exact solution, the GH constraint and the Hamiltonian and momentum constraints.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GhTestbedRow {
    pub t: f64,
    /// Gauge wave: RMS of g_xx − exact; linear wave: max |g_zz − exact|; robust stability: max |g − η|.
    pub error: f64,
    /// RMS of |C_a|.
    pub gh_constraint: f64,
    pub hamiltonian_l2: f64,
    pub momentum_l2: f64,
}

impl GhTestbed {
    pub fn courant(&self) -> f64 {
        match self {
            GhTestbed::RobustStability => 0.5,
            _ => 0.25,
        }
    }

    pub fn name(&self) -> String {
        match self {
            GhTestbed::RobustStability => "robust-stability".into(),
            GhTestbed::LinearWave => "linear-wave".into(),
            GhTestbed::GaugeWave { amplitude } => format!("gauge-wave-{amplitude}"),
        }
    }

    fn spacetime(&self) -> Box<dyn Spacetime> {
        match *self {
            GhTestbed::RobustStability => Box::new(data::Flat),
            GhTestbed::LinearWave => Box::new(LinearWave { amplitude: 1e-8 }),
            GhTestbed::GaugeWave { amplitude } => Box::new(GaugeWave { amplitude }),
        }
    }
}

/// The channel with the test's data at t = 0.
pub fn initial_grid(test: GhTestbed, rho: usize) -> GhGrid {
    let n = 50 * rho;
    let mut g = GhGrid::new_box([n, 1, 1], 1.0 / n as f64);
    let st = test.spacetime();
    g.fill(|x| data::fields(st.as_ref(), 0.0, x));
    if test == GhTestbed::RobustStability {
        data::add_noise(g.raw_mut(), rho);
    }
    g
}

/// The row of `g` at time t.
pub fn measure(test: GhTestbed, g: &GhGrid, t: f64, params: &GhParams) -> GhTestbedRow {
    let st = test.spacetime();
    let n = g.dims()[0];
    let (mut emax, mut e2) = (0.0f64, 0.0);
    for ix in 0..n {
        let x = g.point(ix, 0, 0);
        let exact = st.metric(t, x);
        let u = g.at(ix, 0, 0);
        let e = match test {
            GhTestbed::LinearWave => u[G + 9] - exact[9],
            GhTestbed::GaugeWave { .. } => u[G + 4] - exact[4],
            GhTestbed::RobustStability => (0..10).map(|c| u[G + c] - exact[c]).fold(0.0f64, |m, v| if v.abs() > m.abs() { v } else { m }),
        };
        emax = emax.max(e.abs());
        e2 += e * e;
    }
    let error = if matches!(test, GhTestbed::GaugeWave { .. }) { (e2 / n as f64).sqrt() } else { emax };
    let c = g.to_z4c().periodic_constraints();
    GhTestbedRow { t, error, gh_constraint: g.constraint_rms(params, |_| true), hamiltonian_l2: c.hamiltonian_l2, momentum_l2: c.momentum_l2 }
}

/// Run a testbed to `t_end`, a row at t = 0 and every `every` crossing times; Err(t) if the state stops being finite.
pub fn run(test: GhTestbed, rho: usize, t_end: f64, every: f64, eps_ko: f64, params: &GhParams, mut row: impl FnMut(&GhTestbedRow)) -> Result<(), f64> {
    let mut g = initial_grid(test, rho);
    let dt = test.courant() / (50 * rho) as f64;
    let steps_per_out = (every / dt).round() as usize;
    let n_out = (t_end / every).round() as usize;
    row(&measure(test, &g, 0.0, params));
    let mut step = 0usize;
    for _ in 0..n_out {
        for _ in 0..steps_per_out {
            g.step_rk4(dt, params, eps_ko);
            step += 1;
        }
        let t = step as f64 * dt;
        if !g.finite() {
            return Err(t);
        }
        row(&measure(test, &g, t, params));
    }
    Ok(())
}
