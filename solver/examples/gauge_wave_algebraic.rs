//! The gauge wave in the puncture gauge with det γ̃ = 1 and tr Ã = 0 imposed after every step, or not
//! (`verification/side-by-side/gauge-wave/algebraic/PLAN.md`). The run is that of `roemer testbed gauge-wave-A --gauge puncture-ch`.
//!
//! `gauge_wave_algebraic FORMULATION AMPLITUDE RHO IMPOSE(0|1) T_END EVERY` writes a table to the standard output.
use numerical_relativity::spacetime::testbeds::{Testbed, TestbedGauge, TestbedRow, TestbedRun, initial_grid, measure};
use numerical_relativity::spacetime::z4c::Formulation;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let [formulation, amplitude, rho, impose, t_end, every] = &a[..] else {
        return Err("gauge_wave_algebraic FORMULATION AMPLITUDE RHO IMPOSE T_END EVERY".into());
    };
    let r = TestbedRun {
        test: Testbed::GaugeWave { amplitude: amplitude.parse()? },
        rho: rho.parse()?,
        t_end: t_end.parse()?,
        every: every.parse()?,
        eps_ko: 0.02,
        kappa1: 0.02,
        divide_by_lapse: false,
        gauge: TestbedGauge::PunctureCh,
        formulation: Formulation::parse(formulation).ok_or("formulation")?,
    };
    let params = r.params().with_impose_algebraic_constraints(impose == "1");
    let mut g = initial_grid(r.test, r.rho);
    let dt = r.test.courant() / (50 * r.rho) as f64;
    let between = (r.every / dt).round() as usize;
    println!("{},det,trace", TestbedRow::HEADER);
    for q in 0..=(r.t_end / r.every).round() as usize {
        if q > 0 {
            (0..between).for_each(|_| g.step_rk4(dt, &params, r.eps_ko));
        }
        let v = g.algebraic_violation();
        let row = measure(r.test, &g, (q * between) as f64 * dt);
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
    Ok(())
}
