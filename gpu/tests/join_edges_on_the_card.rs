//! Run files with `[evolution] join_uncopied` and `join_refill` on one card against the processor, in every bit of the output and of the state at the
//! end: every file of `solver/tests/common/join_edges.rs`, straight and stopped on the card and resumed on the processor. On the processor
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
        Ended::read(&out)
    };
    let card = on_gpu(&f.text);
    let cpu = go("processor", None, &f.text);
    for (what, e) in [("card", go("card", None, &card)), ("card, then processor", go("card_processor", Some(&card), &f.text)), ("processor, then card", go("processor_card", Some(&f.text), &card))] {
        let c = assert_same(&format!("{name}: processor against {what}"), &cpu, &e);
        println!("{name}: {what}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! on_cards {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { on_the_card(stringify!($name)); } )* };
}
on_cards!(z4c_uncopied_0, z4c_uncopied_2, ccz4_both, bssn_refill, bssn_both, moving, adaptive, boson_star);
