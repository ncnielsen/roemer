//! Short run files with `[evolution] outer_edge = "sommerfeld"`, one for every path that evolves the Z4c variables in an open box: the
//! files of [`imposed`] with this key in the place of theirs, without the cosmological one, whose box has no edge. Used by
//! `tests/outer_edge_runs.rs` and by the GPU crate's `tests/outer_edge_on_the_card.rs`.
#![allow(dead_code)]

use super::equality;
#[path = "imposed.rs"]
pub mod imposed;
pub use imposed::{run, File};

pub const KEY: &str = "outer_edge = \"sommerfeld\"\n";

pub fn files() -> Vec<File> {
    let mut all = imposed::files();
    all.retain(|f| f.name != "cosmology");
    for f in &mut all {
        f.text = f.text.replace(imposed::KEY, KEY);
        assert_eq!(f.text.matches(KEY).count(), 1, "{}", f.name);
    }
    all
}

pub fn without_the_key(f: &File) -> String {
    assert!(f.text.contains(KEY));
    f.text.replace(KEY, "")
}
