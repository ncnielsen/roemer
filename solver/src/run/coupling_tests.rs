//! A run file with the coupling of points and cells to fourth order: stopped and resumed (criterion C6 of
//! `verification/star-balance/fourth-order-metric/PLAN_0.18.md`).

use super::output::RunOutput;
use super::runfile::parse;
use super::runner::{run_with, RunOptions};

/// A magnetised star on two levels, the finer box following it.
const STAR: &str = r#"
format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.25
[evolution.damping]
kappa1 = 0.02
[fluid]
coupling = "fourth_order"
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.magnetic]
b_max = 1e-4
n_s = 1
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "magnetic"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.25
r_out = 4.0
"#;

#[test]
fn a_run_with_the_coupling_to_fourth_order_resumes_with_the_same_bits() {
    let base = std::env::temp_dir().join(format!("nr_coupling_{}", std::process::id()));
    let (straight, resumed) = (base.join("straight"), base.join("resumed"));
    let (run, means) = (parse(STAR).unwrap(), parse(&STAR.replace("coupling = \"fourth_order\"", "")).unwrap());
    let opts = RunOptions::default();
    run_with(&run, "star", &straight, &[], &opts, |_| {}).unwrap();
    run_with(&run, "star", &resumed, &[], &opts.clone().stop_after_steps(Some(2)), |_| {}).unwrap();
    // (taken up without the key it is another run)
    let e = run_with(&means, "star", &resumed, &[], &opts, |_| {}).unwrap_err().to_string();
    assert!(e.contains("coupling"), "{e}");
    run_with(&run, "star", &resumed, &[], &opts, |_| {}).unwrap();
    let bits = |dir: &std::path::Path, s: &str| RunOutput::read(&dir.join("star.h5")).unwrap().series(s).unwrap().rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    for s in ["fluid", "magnetic", "constraints"] {
        let whole = bits(&straight, s);
        assert!(!whole.is_empty() && whole == bits(&resumed, s), "{s}: the resumed run differs");
    }
    let _ = std::fs::remove_dir_all(&base);
}
