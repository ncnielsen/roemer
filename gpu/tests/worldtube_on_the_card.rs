//! The record of the observer `cce_worldtube` is the same on the card as on the processor, in every bit, with the default rings.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test worldtube_on_the_card`

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::run_with;
use numerical_relativity_gpu::gpu_options;

#[test]
fn the_worldtube_is_read_alike_on_the_card() {
    if !numerical_relativity_gpu::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let dir = std::env::temp_dir().join(format!("roemer_worldtube_card_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let run = |device: &str| {
        let text = format!(
            "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.25\npoints = 33\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.353, 0.047, 0.051]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.25\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"{device}\"\n[[observe]]\nkind = \"cce_worldtube\"\nevery = 0.0625\nradius = 2.4\nl_max = 6\n"
        );
        run_with(&parse(&text).unwrap(), device, &dir, &[], &gpu_options(), |_| {}).unwrap();
        let out = RunOutput::read(&dir.join(format!("{device}.h5"))).unwrap();
        assert_eq!(out.attr("cce_worldtube_rings"), Some("48"));
        out.series("cce_worldtube").unwrap().rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>()
    };
    let (cpu, card) = (run("cpu"), run("gpu"));
    assert_eq!(cpu, card);
    assert!(cpu.len() == 5 * 1121 && cpu.iter().all(|b| f64::from_bits(*b).is_finite()));
    let _ = std::fs::remove_dir_all(&dir);
}
