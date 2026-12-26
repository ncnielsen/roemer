//! A horizon that nearly fills its box is found on the card as on the processor, and one that does not fit is reported alike, in every bit of the output.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test horizon_search_start_on_the_card`

#[path = "../../solver/tests/common/small_box.rs"]
mod small_box;

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::run_with;
use numerical_relativity_gpu::gpu_options;
use small_box::{hole, observer, TIGHT, TOO_SMALL};

#[test]
fn the_search_is_the_processors() {
    if !numerical_relativity_gpu::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let dir = std::env::temp_dir().join(format!("roemer_horizon_search_start_card_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let run = |size: f64, device: &str| {
        let mut lines = Vec::new();
        run_with(&parse(&hole(size, device, &observer(size, ""))).unwrap(), device, &dir, &[], &gpu_options(), |l| lines.push(l.to_string())).unwrap();
        let out = RunOutput::read(&dir.join(format!("{device}.h5"))).unwrap();
        let masses: Vec<f64> = out.series("horizon").unwrap().rows.iter().map(|r| r[1]).collect();
        let rows: Vec<u64> = out.series("horizon").unwrap().rows.iter().flatten().map(|v| v.to_bits()).collect();
        let said: Vec<String> = lines.iter().filter(|l| l.contains("warning: observer")).map(|l| l.trim_start_matches(device).to_string()).collect();
        (masses, rows, out.attr("horizon_left_box").map(str::to_string), said)
    };
    for (size, found) in [(TIGHT, true), (TOO_SMALL, false)] {
        let (cpu, card) = (run(size, "cpu"), run(size, "gpu"));
        println!("{:?} {:?}", card.0, card.3);
        assert_eq!((&cpu.1, &cpu.2, &cpu.3), (&card.1, &card.2, &card.3));
        assert!(cpu.0.len() == 3 && cpu.0.iter().all(|m| if found { (m - 1.0).abs() < 2e-3 } else { m.is_nan() }));
        assert_eq!(cpu.3.len(), usize::from(!found));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
