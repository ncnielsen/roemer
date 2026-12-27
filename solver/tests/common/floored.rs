// Run files in which the floor of χ acts (`spacetime::chi_floor`), shared by the processor's and the card's tests.

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::Path;

/// A black hole's puncture so close to a grid point that χ = ψ⁻⁴ is below 10⁻⁶ there (ψ > 31.6: r < M/61), on two levels.
#[allow(dead_code)] // (not every test that shares this file has a hole)
pub fn hole(device: &str) -> String {
    format!(
        "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.16\npoints = 17\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.002, 0.003, 0.004]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.16\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"adm\"\nevery = 0.04\nradius = 0.6\n[device]\nkind = \"{device}\"\n"
    )
}

/// The output of `text`, and the lines of its log about the floor.
pub fn run(text: &str, name: &str, dir: &Path, opts: &RunOptions) -> (RunOutput, Vec<String>) {
    let rf = numerical_relativity::run::runfile::parse(text).unwrap();
    let mut lines = Vec::new();
    run_with(&rf, name, dir, &[], opts, |l| lines.push(l.to_string())).unwrap();
    let out = RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap_or_default();
    (out, lines.into_iter().filter(|l| l.contains("chi is below")).collect())
}
