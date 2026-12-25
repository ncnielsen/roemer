//! What a run says of the floor of χ (`spacetime::chi_floor`) is the same text on the processor and on a card.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test chi_floor_on_the_card`

#[path = "../../solver/tests/common/floored.rs"]
mod floored;

use numerical_relativity::spacetime::chi_floor::CHI_FLOOR_ATTR;

#[test]
fn the_count_is_the_same_on_the_processor_and_on_the_card() {
    if !numerical_relativity_gpu::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let dir = std::env::temp_dir().join(format!("roemer_chi_floor_card_{}", std::process::id()));
    let opts = numerical_relativity_gpu::gpu_options().checkpoint_minutes(1e9);
    let (a, la) = floored::run(&floored::hole("cpu"), "cpu", &dir, &opts);
    let (b, lb) = floored::run(&floored::hole("gpu"), "gpu", &dir, &opts);
    println!("{:?}", a.attr(CHI_FLOOR_ATTR));
    assert!(a.attr(CHI_FLOOR_ATTR).is_some() && la.len() == 1 && lb.len() == 1);
    assert_eq!(a.attr(CHI_FLOOR_ATTR), b.attr(CHI_FLOOR_ATTR));
    assert_eq!(la[0].replace("cpu:", "gpu:"), lb[0]);
    let _ = std::fs::remove_dir_all(&dir);
}
