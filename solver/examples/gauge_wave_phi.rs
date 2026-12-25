//! The gauge wave in the puncture gauge with φ = −¼ ln χ evolved in the place of χ (`verification/side-by-side/gauge-wave/phi/PLAN.md`): on a line of
//! points, with the solver's own pointwise equations. An experiment, not a part of the product; the solver evolves χ.
//!
//!     gauge_wave_phi run FORMULATION AMPLITUDE RHO CHI|PHI TRACE_OUT(0|1) T_END EVERY      a table to the standard output
//!     gauge_wave_phi step IN OUT FORMULATION H DT STEPS CHI|PHI TRACE_OUT(0|1)             IN, OUT: 22 numbers a line, χ in the first column
//!
//! With CHI the run is that of the solver, to the last bit. With PHI the derivatives of χ in the equations come from differences of φ, and φ itself is
//! advected, dissipated and stepped. TRACE_OUT takes the trace out of Ã after every step.
use numerical_relativity::spacetime::testbeds::{Testbed, TestbedGauge, TestbedRow, TestbedRun, initial_grid, measure};
use numerical_relativity::spacetime::z4c::{
    Formulation, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA, Z4C_FIELDS as F, Z4cDerivs, Z4cMatter, Z4cParams, advect_upwind4, inverse, sym6, z4c_rhs,
};
use numerical_relativity::spacetime::z4c_grid::Z4cGrid;

type Failure = Box<dyn std::error::Error>;
const DISSIPATION: f64 = 0.02;

struct Line {
    h: f64,
    phi: bool,
    trace_out: bool,
    p: Z4cParams,
    /// The fields point by point; φ in the place of χ if `phi`.
    y: Vec<f64>,
}

impl Line {
    fn new(data: &[f64], h: f64, phi: bool, trace_out: bool, p: Z4cParams) -> Self {
        let mut y = data.to_vec();
        if phi {
            y.iter_mut().skip(Z_CHI).step_by(F).for_each(|v| *v = -0.25 * v.ln());
        }
        Self { h, phi, trace_out, p, y }
    }

    /// The fields with χ in its place.
    fn fields(&self) -> Vec<f64> {
        let mut out = self.y.clone();
        if self.phi {
            out.iter_mut().skip(Z_CHI).step_by(F).for_each(|v| *v = (-4.0 * *v).exp());
        }
        out
    }

    fn rhs(&self, data: &[f64]) -> Vec<f64> {
        let (n, h) = (data.len() / F, self.h);
        let mut out = vec![0.0; data.len()];
        for ix in 0..n {
            let base: [usize; 7] = std::array::from_fn(|k| (ix + n + k - 3) % n * F);
            let at = |k: isize, f: usize| data[base[(k + 3) as usize] + f];
            // the solver takes the differences along all three axes; along the two where nothing changes they leave rounding, kept here
            let along = |a: usize, k: isize, f: usize| at(if a == 0 { k } else { 0 }, f);
            let d1 = |a: usize, f: usize| (-along(a, 2, f) + 8.0 * along(a, 1, f) - 8.0 * along(a, -1, f) + along(a, -2, f)) / (12.0 * h);
            let d2 = |a: usize, b: usize, f: usize| {
                if a == b {
                    let u = |k| along(a, k, f);
                    return (-u(2) + 16.0 * u(1) - 30.0 * u(0) + 16.0 * u(-1) - u(-2)) / (12.0 * (h * h));
                }
                let w = [(-2isize, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)];
                let mut s = 0.0;
                for (i, wi) in w {
                    for (j, wj) in w {
                        s += wi * wj * at(if a == 0 { i } else if b == 0 { j } else { 0 }, f);
                    }
                }
                s / (144.0 * (h * h))
            };
            let mut u: [f64; F] = data[ix * F..(ix + 1) * F].try_into().unwrap();
            let mut d = Z4cDerivs::default();
            for k in 0..3 {
                (d.dchi[k], d.dkhat[k], d.dtheta[k], d.dalpha[k]) = (d1(k, Z_CHI), d1(k, Z_KHAT), d1(k, Z_THETA), d1(k, Z_ALPHA));
                d.dgt[k] = std::array::from_fn(|c| d1(k, Z_GT + c));
                d.dgam[k] = std::array::from_fn(|i| d1(k, Z_GAM + i));
                d.dbeta[k] = std::array::from_fn(|i| d1(k, Z_BETA + i));
                for l in k..3 {
                    let q = [3 * k + l, 3 * l + k];
                    let (chi, alpha) = (d2(k, l, Z_CHI), d2(k, l, Z_ALPHA));
                    let gt = std::array::from_fn(|c| d2(k, l, Z_GT + c));
                    let beta = std::array::from_fn(|i| d2(k, l, Z_BETA + i));
                    for q in q {
                        (d.ddchi[q], d.ddalpha[q], d.ddgt[q], d.ddbeta[q]) = (chi, alpha, gt, beta);
                    }
                }
            }
            if self.phi {
                let chi = (-4.0 * u[Z_CHI]).exp();
                let first = d.dchi;
                for q in 0..9 {
                    d.ddchi[q] = chi * (16.0 * first[q / 3] * first[q % 3] - 4.0 * d.ddchi[q]);
                }
                d.dchi = first.map(|v| -4.0 * chi * v);
                u[Z_CHI] = chi;
            }
            let mut adv = [0.0; F];
            if (0..3).any(|i| u[Z_BETA + i] != 0.0) {
                adv = std::array::from_fn(|f| (0..3).map(|k| advect_upwind4(|s| along(k, s, f), u[Z_BETA + k], h)).sum());
            }
            let advected = adv[Z_CHI];
            if self.phi {
                adv[Z_CHI] = 0.0;
            }
            let mut r = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &self.p);
            if self.phi {
                r[Z_CHI] = -r[Z_CHI] / (4.0 * u[Z_CHI]) + advected;
            }
            let scale = DISSIPATION / (64.0 * h);
            for f in 0..F {
                let six = |v: &dyn Fn(isize) -> f64| v(3) - 6.0 * v(2) + 15.0 * v(1) - 20.0 * v(0) + 15.0 * v(-1) - 6.0 * v(-2) + v(-3);
                let across = six(&|_| at(0, f)); // the two axes along which nothing changes: rounding only, as in the solver
                let sum = 0.0 + six(&|k| at(k, f)) + across + across;
                out[ix * F + f] = r[f] + scale * sum;
            }
        }
        out
    }

    /// One classical Runge–Kutta step, in the order of operations of `Z4cGrid::step_rk4`.
    fn step(&mut self, dt: f64) {
        let mut sum = self.rhs(&self.y);
        let mut k = sum.clone();
        for (ahead, weight) in [(0.5 * dt, 2.0), (0.5 * dt, 2.0), (dt, 1.0)] {
            let stage: Vec<f64> = self.y.iter().zip(&k).map(|(y, k)| y + ahead * k).collect();
            k = self.rhs(&stage);
            sum.iter_mut().zip(&k).for_each(|(a, k)| *a += weight * k);
        }
        self.y.iter_mut().zip(&sum).for_each(|(v, a)| *v += dt / 6.0 * a);
        if self.trace_out {
            for u in self.y.chunks_exact_mut(F) {
                let metric: [f64; 6] = u[Z_GT..Z_GT + 6].try_into().unwrap();
                let inv = inverse(&metric);
                let trace: f64 = (0..9).map(|q| inv[sym6(q / 3, q % 3)] * u[Z_AT + sym6(q / 3, q % 3)]).sum();
                (0..6).for_each(|c| u[Z_AT + c] -= metric[c] * trace / 3.0);
            }
        }
    }
}

fn settings(formulation: &str, amplitude: f64, rho: usize) -> Result<TestbedRun, Failure> {
    Ok(TestbedRun {
        test: Testbed::GaugeWave { amplitude },
        rho,
        t_end: 0.0,
        every: 1.0,
        eps_ko: DISSIPATION,
        kappa1: 0.02,
        divide_by_lapse: false,
        gauge: TestbedGauge::PunctureCh,
        formulation: Formulation::parse(formulation).ok_or("formulation")?,
    })
}

fn variable(s: &str) -> Result<bool, Failure> {
    match s {
        "chi" => Ok(false),
        "phi" => Ok(true),
        _ => Err("chi or phi".into()),
    }
}

fn main() -> Result<(), Failure> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.iter().map(|s| s.as_str()).collect::<Vec<_>>()[..] {
        ["run", formulation, amplitude, rho, which, trace_out, t_end, every] => {
            let r = settings(formulation, amplitude.parse()?, rho.parse()?)?;
            let mut g: Z4cGrid = initial_grid(r.test, r.rho);
            let mut line = Line::new(g.raw(), g.h(), variable(which)?, trace_out == "1", r.params());
            let dt = r.test.courant() / (50 * r.rho) as f64;
            let (t_end, every): (f64, f64) = (t_end.parse()?, every.parse()?);
            let between = (every / dt).round() as usize;
            println!("{},det,trace", TestbedRow::HEADER);
            for q in 0..=(t_end / every).round() as usize {
                if q > 0 {
                    (0..between).for_each(|_| line.step(dt));
                }
                g.raw_mut().copy_from_slice(&line.fields());
                let (row, v) = (measure(r.test, &g, (q * between) as f64 * dt), g.algebraic_violation());
                println!("{},{:e},{:e}", row.csv(), v.det, v.trace);
                if !g.raw().iter().all(|v| v.is_finite()) {
                    println!("# not finite");
                    break;
                }
                if row.alpha_max < 0.2 {
                    println!("# the lapse has collapsed");
                    break;
                }
            }
        }
        ["step", input, output, formulation, h, dt, steps, which, trace_out] => {
            let data: Vec<f64> = std::fs::read_to_string(input)?.split_whitespace().map(|v| v.parse()).collect::<Result<_, _>>()?;
            let p = settings(formulation, 0.0, 1)?.params().with_damping(0.0, 0.0);
            let mut line = Line::new(&data, h.parse()?, variable(which)?, trace_out == "1", p);
            let dt: f64 = dt.parse()?;
            (0..steps.parse::<usize>()?).for_each(|_| line.step(dt));
            let text: Vec<String> = line.fields().chunks_exact(F).map(|u| u.iter().map(|v| format!("{v:e}")).collect::<Vec<_>>().join(" ")).collect();
            std::fs::write(output, text.join("\n") + "\n")?;
        }
        _ => return Err("see the head of solver/examples/gauge_wave_phi.rs".into()),
    }
    Ok(())
}
