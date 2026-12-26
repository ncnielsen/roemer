//! Run files with `[evolution] join_order = 6` on the GPU against the processor, in every bit of the output and of the state at the end: every
//! file of `solver/tests/common/join_order.rs` on one card, stopped on the card and resumed on the processor, and on two cards in small
//! blocks. (Two computers: `golden_computers.rs`.) On the processor `join_order_runs.rs` shows that the key changes the runs.
//!
//! In emulation, halos and bands that have not been filled are NaN, so a block that read a parent's point it does not hold would show it.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test join_order_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../../solver/tests/common/join_order.rs"]
mod join_order;

use equality::{assert_same, on_gpu, scratch, Ended};
use join_order::{files, run};
use numerical_relativity_gpu::gpu_options;

/// Two equal cards with given numbers, so that each gets a part, and blocks of about 8 points.
fn two_cards(text: &str) -> String {
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\n";
    format!("{}gpus = 2\nblock_points = 8\n{card}{card}[[device.machine.link]]\nbetween = \"cards\"\ndelay_us = 40\ngb_per_s = 15\n", on_gpu(text))
}

fn everywhere(name: &str) {
    if !numerical_relativity_gpu::gpu_available() {
        println!("{name} skipped: no GPU device");
        return;
    }
    let f = files().into_iter().find(|f| f.name == name).unwrap();
    let dir = scratch(&format!("join_order_card_{name}"));
    let go = |tag: &str, first: Option<&str>, text: &str| {
        let out = dir.join(tag);
        if let Some(first) = first {
            run(first, &out, gpu_options(), Some(2));
        }
        let log = run(text, &out, gpu_options(), None);
        assert_eq!(first.is_some(), log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}, {tag}: {log:?}");
        (Ended::read(&out), log)
    };
    let card = on_gpu(&f.text);
    let cpu = go("processor", None, &f.text).0;
    assert!(cpu.state(f.state).iter().all(|v| v.is_finite()));
    let same = |what: &str, e: &Ended| {
        let c = assert_same(&format!("{name}: processor against {what}"), &cpu, e);
        println!("{name}: {what}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    };
    same("card", &go("card", None, &card).0);
    same("card, then processor", &go("card_processor", Some(&card), &f.text).0);
    let has = numerical_relativity_gpu::device::card_count();
    if has < 2 {
        println!("{name}: two cards skipped: {has} of 2 cards");
    } else {
        let (e, log) = go("two_cards", None, &two_cards(&f.text));
        let line = log.iter().find(|l| l.contains("blocks (on each card)")).unwrap_or_else(|| panic!("{name}: {log:?}"));
        assert!(line.contains(": 2 card") && !line.contains("+ 0)"), "{line}");
        same("two cards", &e);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! on_cards {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { everywhere(stringify!($name)); } )* };
}
on_cards!(hole, chains, adaptive, boson_star);
