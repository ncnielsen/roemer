//! The second mass column of an adjusted boson-star binary, on the GPU and after a resume.

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{run_with, RunOptions};

const TEXT: &str = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 0.8
points = 33
levels = 2
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
superposition = "adjusted"
[[initial_data.star]]
central_amplitude = 0.07
position = [-2.4, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[[initial_data.star]]
central_amplitude = 0.07
position = [2.4, 0.0, 0.0]
velocity = [-0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "adm"
every = 0.4
radius = 9.0
"#;

/// The `adm` series of an adjusted binary has the fourth column `M_ADM_f`, and the GPU's rows, straight and resumed, equal the processor's
/// in every bit; the plain superposition, whose metric tends to δ, has the three columns as before.
#[test]
fn gpu_adjusted_binary_far_metric_mass_matches_cpu() {
    if !crate::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let base = std::env::temp_dir().join(format!("nr_gpu_far_metric_{}", std::process::id()));
    let parse = |t: &str| numerical_relativity::run::runfile::parse(t).unwrap();
    let on_gpu = parse(&(TEXT.to_string() + "[device]\nkind = \"gpu\"\n"));
    let opts = crate::gpu_options();
    let read = |d: &str| RunOutput::read(&base.join(d).join("b.h5")).unwrap().series("adm").unwrap().clone();
    run_with(&parse(TEXT), "b", &base.join("cpu"), &[], &RunOptions::default(), |_| {}).unwrap();
    run_with(&on_gpu, "b", &base.join("gpu"), &[], &opts, |_| {}).unwrap();
    run_with(&on_gpu, "b", &base.join("resumed"), &[], &opts.clone().stop_after_steps(Some(3)), |_| {}).unwrap();
    run_with(&on_gpu, "b", &base.join("resumed"), &[], &opts, |_| {}).unwrap();
    run_with(&parse(&TEXT.replace("adjusted", "plain")), "b", &base.join("plain"), &[], &RunOptions::default(), |_| {}).unwrap();
    let (cpu, gpu, resumed, plain) = (read("cpu"), read("gpu"), read("resumed"), read("plain"));
    let _ = std::fs::remove_dir_all(&base);
    assert_eq!(cpu.columns, ["t", "M_ADM", "J_z", "M_ADM_f"]);
    assert_eq!(plain.columns, ["t", "M_ADM", "J_z"]);
    println!("{:?}", cpu.rows);
    assert!(cpu.rows.len() >= 3 && cpu.rows.iter().all(|r| r.iter().all(|v| v.is_finite()) && (r[3] / r[1] - 1.0).abs() > 1e-3));
    let bits = |s: &numerical_relativity::run::output::Series| s.rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&cpu), bits(&gpu), "the GPU's rows differ");
    assert_eq!(bits(&cpu), bits(&resumed), "the resumed run's rows differ");
}
