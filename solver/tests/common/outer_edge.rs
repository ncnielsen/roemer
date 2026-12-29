//! Short run files with `[boundary] kind = "sommerfeld"`, one for every path that evolves the Z4c variables in an open box: the
//! files of [`imposed`] with this key in the place of theirs, without the cosmological one, whose box has no edge. Used by
//! `tests/outer_edge_runs.rs` and by the GPU crate's `tests/outer_edge_on_the_card.rs`.
#![allow(dead_code)]

use super::equality;
#[path = "imposed.rs"]
pub mod imposed;
pub use imposed::{run, File};

pub const KEY: &str = "[boundary]\nkind = \"sommerfeld\"\n";

/// The band of the default with another power of its fall-off.
pub const CUBED: &str = "[boundary]\nfall_off = 3.0\n";

/// The same files with [`CUBED`] in the place of [`KEY`].
pub fn files_cubed() -> Vec<File> {
    let mut all = files();
    all.iter_mut().for_each(|f| f.text = f.text.replace(KEY, CUBED));
    all
}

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
    let key = [KEY, CUBED].into_iter().find(|k| f.text.contains(k)).expect("a key of the outer edge");
    f.text.replace(key, "")
}
