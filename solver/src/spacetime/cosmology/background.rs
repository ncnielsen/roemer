//! The error of a run's time steps in the homogeneous background: one point of a homogeneous universe, stepped with the
//! run's own right-hand side and its own list of time steps, against the exact solution a = H₀τ, H = 1/(H₀τ²).
//!
//! It depends on the run file alone and costs a few microseconds per step, so `roemer check` says it before a run and the
//! run says it at its start. It holds the error of the time step in the expansion; that of the grid spacing, and that of the
//! time step in waves and sound (`[evolution] courant`), it does not see.

use super::fluid::{con2prim, metric, source, stress_energy};
use super::{lapse_rhs, CosmoGauge, COSMO_FIELDS};
use crate::spacetime::z4c::{z4c_rhs, Z4cDerivs, Z4cMatter, Z4cParams, CHI_FLOOR, Z4C_FIELDS, Z_ALPHA, Z_CHI, Z_GT, Z_KHAT, Z_THETA};

/// The largest relative error of the scale factor and of the Hubble rate without a warning. The density (∝ a⁻⁴) is then off
/// by at most about 0.4 %.
pub const BACKGROUND_TOLERANCE: f64 = 1e-3;

/// The attribute of a run's output that holds [`BackgroundError::text`]; absent when the error is below the tolerance.
pub const BACKGROUND_ATTR: &str = "background_error";

type State = [f64; COSMO_FIELDS];

/// The homogeneous universe of `gauge` at one point, stepped as [`super::CosmoEvolver`] steps a grid.
#[derive(Clone, Copy, Debug)]
pub struct Background {
    pub u: State,
    pub tau: f64,
    params: Z4cParams,
    gauge: CosmoGauge,
}

impl Background {
    /// At τ_ini, with a = 1.
    pub fn new(params: Z4cParams, gauge: CosmoGauge) -> Self {
        let tau = gauge.tau_ini();
        let mut u = [0.0; COSMO_FIELDS];
        for k in [Z_CHI, Z_GT, Z_GT + 3, Z_GT + 5, Z_ALPHA] {
            u[k] = 1.0;
        }
        u[Z_KHAT] = gauge.k_ref(tau);
        u[Z4C_FIELDS] = gauge.rho_ref(tau);
        Self { u, tau, params, gauge }
    }

    fn rhs(&self, u: &State, tau: f64) -> State {
        let z: &[f64; Z4C_FIELDS] = u[..Z4C_FIELDS].try_into().expect("22 fields");
        let fluid = &u[Z4C_FIELDS..];
        let (g, gi, sqrtg) = metric(z[Z_CHI], z[Z_GT..Z_GT + 6].try_into().expect("6 components"));
        let m = stress_energy(fluid, &g, &gi, sqrtg);
        let mut out = [0.0; COSMO_FIELDS];
        out[..Z4C_FIELDS].copy_from_slice(&z4c_rhs(z, &Z4cDerivs::default(), &[0.0; Z4C_FIELDS], &Z4cMatter { rho: m.rho, s_i: m.s_i, s_ij: m.s_ij, s: m.s }, &self.params));
        out[Z4C_FIELDS..].copy_from_slice(&source(z, &[[0.0; Z4C_FIELDS]; 3], fluid, &con2prim(fluid, &gi, sqrtg)));
        out[Z_ALPHA] += lapse_rhs(z[Z_ALPHA], z[Z_KHAT] + 2.0 * z[Z_THETA], &self.gauge.lapse_coefficients(tau));
        out
    }

    /// One classical Runge–Kutta step.
    pub fn step(&mut self, dt: f64) {
        let (y, t) = (self.u, self.tau);
        let at = |k: &State, c: f64| -> State { std::array::from_fn(|i| y[i] + c * k[i]) };
        let k1 = self.rhs(&y, t);
        let k2 = self.rhs(&at(&k1, 0.5 * dt), t + 0.5 * dt);
        let k3 = self.rhs(&at(&k2, 0.5 * dt), t + 0.5 * dt);
        let k4 = self.rhs(&at(&k3, dt), t + dt);
        self.u = std::array::from_fn(|i| y[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        self.tau = t + dt;
    }

    /// The scale factor a = χ^(−1/2) and the Hubble rate −K/3, relative to the exact ones, less 1.
    pub fn errors(&self) -> [f64; 2] {
        let k = self.u[Z_KHAT] + 2.0 * self.u[Z_THETA];
        [self.u[Z_CHI].powf(-0.5) / self.gauge.a_ref(self.tau) - 1.0, k / self.gauge.k_ref(self.tau) - 1.0]
    }
}

/// The largest error of the background over a run's steps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BackgroundError {
    /// The largest relative error of the scale factor or the Hubble rate, and when (infinite when the background is no longer finite).
    pub largest: f64,
    pub at: f64,
    /// When it first passed [`BACKGROUND_TOLERANCE`].
    pub passed: Option<f64>,
    /// The relative errors (with their signs) of the scale factor and of the Hubble rate at the last time compared.
    pub end: [f64; 2],
    pub end_at: f64,
}

impl BackgroundError {
    /// Of the steps `dts` from τ_ini on. The comparison ends where the floor of χ begins to act (a_ref = 1000), which has its
    /// own warning ([`super::run::expected_chi_floor`]).
    pub fn of(params: Z4cParams, gauge: CosmoGauge, dts: &[f64]) -> Self {
        let mut b = Background::new(params, gauge);
        let mut r = Self { largest: 0.0, at: b.tau, passed: None, end: [0.0; 2], end_at: b.tau };
        for dt in dts {
            b.step(*dt);
            if gauge.a_ref(b.tau).powi(-2) < CHI_FLOOR {
                break;
            }
            let e = b.errors();
            (r.end, r.end_at) = (e, b.tau);
            let worst = e[0].abs().max(e[1].abs());
            let lost = !(e[0].is_finite() && e[1].is_finite());
            if lost || worst > r.largest {
                (r.largest, r.at) = (if lost { f64::INFINITY } else { worst }, b.tau);
            }
            if r.passed.is_none() && r.largest > BACKGROUND_TOLERANCE {
                r.passed = Some(b.tau);
            }
            if lost {
                break;
            }
        }
        r
    }

    /// The numbers in one line, when the tolerance is passed: the output's attribute and the middle of the warning.
    pub fn text(&self) -> Option<String> {
        self.passed.map(|t| {
            format!(
                "a homogeneous universe stepped as this run is off by more than {BACKGROUND_TOLERANCE} from tau = {t:.4} on; largest relative error {:.3e} at tau = {:.4}; at tau = {:.4} the scale factor is off by {:.3e}, the Hubble rate by {:.3e}",
                self.largest, self.at, self.end_at, self.end[0], self.end[1]
            )
        })
    }
}

/// The largest `hubble_courant`, to two digits and below `from`, found to keep the background within the tolerance; `steps` gives the
/// steps of a run with a given one. `None` when a hundredth of `from` is still too large.
pub fn good_hubble_courant(params: Z4cParams, gauge: CosmoGauge, from: f64, steps: impl Fn(f64) -> Vec<f64>) -> Option<f64> {
    let mut c = from;
    while c > 0.01 * from {
        let e = BackgroundError::of(params, gauge, &steps(c)).largest;
        if e <= BACKGROUND_TOLERANCE {
            return Some(c);
        }
        // (the error goes as the fourth power of the step)
        let next = c * (BACKGROUND_TOLERANCE / e).powf(0.25).clamp(0.3, 0.95);
        let digit = 10f64.powi(next.log10().floor() as i32 - 1);
        c = format!("{:.3e}", (next / digit).floor() * digit).parse().expect("a number");
    }
    None
}
