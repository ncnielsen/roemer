//! Short run files with `[evolution] join_order = 6`, one for every path without a fluid that has two levels or more: the files of [`imposed`] with
//! this key in the place of theirs. Used by `tests/join_order_runs.rs` and by the GPU crate's `tests/join_order_on_the_card.rs`.
#![allow(dead_code)]

use super::equality;
#[path = "imposed.rs"]
pub mod imposed;
pub use imposed::{run, File};

pub const KEY: &str = "join_order = 6\n";

pub fn files() -> Vec<File> {
    let mut all = imposed::files();
    all.retain(|f| ["hole", "chains", "adaptive", "boson_star"].contains(&f.name));
    for f in &mut all {
        f.text = f.text.replace(imposed::KEY, KEY);
        if f.name == "chains" {
            // (with the holes at 1.95 the boxes about them have four cells of room)
            f.text = f.text.replace("1.95, 0.05", "1.55, 0.05");
            assert_eq!(f.text.matches("1.55, 0.05").count(), 2);
        }
        assert_eq!(f.text.matches(KEY).count(), 1, "{}", f.name);
    }
    all
}

pub fn without_the_key(f: &File) -> String {
    assert!(f.text.contains(KEY));
    f.text.replace(KEY, "")
}
