//! The checkpoints of earlier versions go on on a card too, to the ends that are recorded for the processor. What is compared: `solver/tests/common/old_checkpoints.rs`.
//! Without a device (and without `--features emulate`) the test says so and passes; with `NR_REQUIRE_GPU` set it fails.
//!
//! `cargo test --release -p roemer-gpu --features emulate --test old_checkpoints_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../../solver/tests/common/old_checkpoints.rs"]
mod old;

use equality::{on_gpu, scratch};
use std::sync::Arc;

#[test]
fn every_old_checkpoint_goes_on() {
    if !roemer_gpu::gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let card = old::Devices { options: roemer_gpu::gpu_options(), gh: Some(Arc::new(roemer_gpu::gh::GhGpu)), sgb: Some(Arc::new(roemer_gpu::sgb::SgbGpu)) };
    old::each(&old::all(), 1, |o| {
        let dir = scratch(&format!("old_card_{}", o.name.replace('/', "_")));
        let run = |text: &str, dir: &std::path::Path, stop| old::run(&card, text, dir, stop);
        if o.cards > 0 {
            // (one that several cards write is written here)
            o.write_if_missing(&dir.join("written"), &format!("{}gpus = {}\nblock_points = 8\n", on_gpu(&o.text), o.cards), run);
        }
        o.go_on(&dir.join("continued"), &on_gpu(&o.text), run);
        std::fs::remove_dir_all(dir).unwrap();
    });
}
