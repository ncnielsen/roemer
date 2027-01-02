//! Run files with `[evolution] join_uncopied` and `join_refill` on one card against the processor, in every bit of the output and of the state at the
//! end: every file of `solver/tests/common/join_edges.rs`, straight and stopped on the card and resumed on the processor; and in blocks of about 8
//! points on one card, straight and resumed from and by whole boxes, and on two cards. In emulation, halos and bands that have not been filled are NaN. (Two computers: `golden_computers.rs`.) On the processor
//! `join_edges_runs.rs` shows that the keys change the runs.
//!
//! `cargo test --release -p roemer-gpu --features emulate --test join_edges_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../../solver/tests/common/join_edges.rs"]
mod join_edges;

use equality::{assert_same, on_gpu, scratch, Ended};
use join_edges::{files, run};
use roemer_gpu::gpu_options;

/// In blocks of about 8 points on so many cards with given numbers, so that none are measured.
fn in_blocks(text: &str, cards: usize) -> String {
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\n";
    let link = if cards > 1 { "[[device.machine.link]]\nbetween = \"cards\"\ndelay_us = 40\ngb_per_s = 15\n" } else { "" };
    format!("{}gpus = {cards}\nblock_points = 8\n{}{link}", on_gpu(text), card.repeat(cards))
}

fn on_the_card(name: &str) {
    if !roemer_gpu::gpu_available() {
        println!("{name} skipped: no GPU device");
        return;
    }
    let f = files().into_iter().find(|f| f.name == name).unwrap();
    let dir = scratch(&format!("join_edges_card_{name}"));
    let go = |tag: &str, first: Option<&str>, text: &str| {
        let out = dir.join(tag);
        if let Some(first) = first {
            run(first, &out, gpu_options(), Some(2));
        }
        let log = run(text, &out, gpu_options(), None);
        assert_eq!(first.is_some(), log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}, {tag}: {log:?}");
        if text.contains("block_points") {
            assert!(log.iter().any(|l| l.contains("blocks (on each card)")), "{name}, {tag}: {log:?}");
        }
        Ended::read(&out)
    };
    let (card, blocks) = (on_gpu(&f.text), in_blocks(&f.text, 1));
    let cpu = go("processor", None, &f.text);
    let mut ends = vec![("card", go("card", None, &card)), ("card, then processor", go("card_processor", Some(&card), &f.text)), ("processor, then card", go("processor_card", Some(&f.text), &card))];
    if !f.keys.contains("join_refill") {
        ends.extend([("blocks", go("blocks", None, &blocks)), ("blocks, then whole boxes", go("blocks_card", Some(&blocks), &card)), ("processor, then blocks", go("processor_blocks", Some(&f.text), &blocks))]);
        if roemer_gpu::device::card_count() > 1 {
            ends.push(("blocks on two cards", go("two_cards", None, &in_blocks(&f.text, 2))));
        }
    }
    for (what, e) in ends {
        let c = assert_same(&format!("{name}: processor against {what}"), &cpu, &e);
        println!("{name}: {what}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! on_cards {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { on_the_card(stringify!($name)); } )* };
}
on_cards!(z4c_uncopied_0, z4c_uncopied_2, ccz4_both, bssn_refill, bssn_both, moving, adaptive, boson_star);
