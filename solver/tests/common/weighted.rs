//! Short run files with `[evolution] dissipation_weight = "sqrt_chi"`, one for every path that evolves the Z4c variables: the files of
//! [`imposed`] with this key in the place of theirs, a hole with the shift-weighted dissipation as well, and one with the
//! metric's Γ in the Ricci tensor as well (`ricci_gamma`; both have a bit in the kernels' flags). Used by
//! `tests/dissipation_weight_runs.rs` and by the GPU crate's `tests/dissipation_weight_on_the_card.rs`.
#![allow(dead_code)]

use super::equality;
#[path = "imposed.rs"]
pub mod imposed;
pub use imposed::{run, File};

pub const KEY: &str = "dissipation_weight = \"sqrt_chi\"\n";

pub fn files() -> Vec<File> {
    let mut all = imposed::files();
    for f in &mut all {
        f.text = f.text.replace(imposed::KEY, KEY);
        assert_eq!(f.text.matches(KEY).count(), 1, "{}", f.name);
    }
    let hole = &all[0];
    assert_eq!(hole.name, "hole");
    let both = File { name: "hole_with_the_shift_weight", text: hole.text.replace(KEY, &format!("{KEY}dissipation_shift_weight = 2.6666666666666665\n")), state: hole.state, fields: hole.fields };
    let ricci = File { name: "hole_with_the_metrics_gamma", text: hole.text.replace(KEY, &format!("{KEY}ricci_gamma = \"from_metric\"\n")), state: hole.state, fields: hole.fields };
    all.extend([both, ricci]);
    all
}

pub fn without_the_key(f: &File) -> String {
    assert!(f.text.contains(KEY));
    f.text.replace(KEY, "")
}
