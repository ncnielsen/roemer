//! The shock tubes without a field of verification/star-defaults-0.20 (its PLAN.md, test 3): what its judge reads. Run by
//! hand: `NR_STAR_DEFAULTS="mc 400" cargo test --release -p roemer-core --lib star_defaults -- --ignored --nocapture`, the
//! reconstruction ("mc", "wenoz", "wenoz+positivity") and the cells. It asserts nothing: the plan's criteria are the judge's.

use super::*;

/// (scheme, label, cells) from `NR_STAR_DEFAULTS`, HLLE throughout as in the run files.
fn asked() -> (FluidScheme, String, usize) {
    let spec = std::env::var("NR_STAR_DEFAULTS").unwrap_or_else(|_| "mc 100".into());
    let (name, n) = spec.split_once(' ').expect("NR_STAR_DEFAULTS = \"reconstruction cells\"");
    let (rec, positivity) = match name.strip_suffix("+positivity") {
        Some(r) => (r, true),
        None => (name, false),
    };
    let reconstruction = Reconstruction::parse(rec).expect("a reconstruction");
    (FluidScheme { reconstruction, riemann: Riemann::Hlle, positivity }, name.to_string(), n.parse().expect("the cells"))
}

/// The four problems at Δt = 0.25 Δx (the runs' Courant number), t = 0.4: the L1 error of the density, and for blast wave 1
/// the constant state, the shell's density and the contact's width as verification/soft-checks/plan_marks.md, check 4.
#[test]
#[ignore = "a study, run by hand"]
fn star_defaults_shocks_without_a_field() {
    let (scheme, label, n) = asked();
    for ((_, g, l, r), name) in problems().into_iter().zip(["two_shocks", "two_rarefactions", "blast_1", "blast_2"]) {
        let out = std::panic::catch_unwind(|| {
            let ex = Exact::new(g, l, r);
            let mut line = Line::new(g, scheme, n, 0.0, 1.0, false, |x| {
                let s = if x < 0.5 { l } else { r };
                [s.rho, s.v, 0.0, 0.0, s.p]
            });
            line.run(0.4, 0.25);
            (ex, line)
        });
        let Ok((ex, line)) = out else {
            println!("SHOCK {name} {label} {n} stopped 1");
            continue;
        };
        let x = |i: usize| (i as f64 + 0.5) * line.h;
        let l1: f64 = (0..n).map(|i| (line.q[i][0] - ex.rho((x(i) - 0.5) / 0.4)).abs() * line.h).sum();
        println!("SHOCK {name} {label} {n} stopped 0");
        println!("SHOCK {name} {label} {n} l1_rho {l1:.6e}");
        if name != "blast_1" {
            continue;
        }
        let tail = 0.5 + 0.4 * Exact::lambda(g, St { rho: ex.rho_l, v: ex.v, p: ex.p }, -1.0);
        let (contact, shock) = (0.5 + 0.4 * ex.v, 0.5 + 0.4 * ex.vs_r);
        let quarter = 0.25 * (shock - tail);
        let median = |k: usize| {
            let mut v: Vec<f64> = (0..n).filter(|&i| x(i) > tail + quarter && x(i) < shock - quarter).map(|i| line.q[i][k]).collect();
            v.sort_by(f64::total_cmp);
            0.5 * (v[(v.len() - 1) / 2] + v[v.len() / 2])
        };
        let shell = (0..n).filter(|&i| x(i) > tail).map(|i| line.q[i][0]).fold(0.0, f64::max);
        let jump = |i: usize| (line.q[i][0] - ex.rho_l) / (ex.rho_r - ex.rho_l);
        let zones = (0..n).filter(|&i| x(i) > tail && x(i) < 0.5 * (contact + shock) && jump(i) > 0.1 && jump(i) < 0.9).count();
        println!("SHOCK {name} {label} {n} velocity_error {:.6e}", (median(1) / ex.v - 1.0).abs());
        println!("SHOCK {name} {label} {n} pressure_error {:.6e}", (median(4) / ex.p - 1.0).abs());
        println!("SHOCK {name} {label} {n} shell_error {:.6e}", (shell / ex.rho_r - 1.0).abs());
        println!("SHOCK {name} {label} {n} contact_zones {zones}");
    }
}
