//! Short run files with `[evolution] join_uncopied` and `join_refill`: nested boxes about a hole in Z4c, CCZ4 and BSSN with both orders of
//! the joins, and the files of [`join_order`], whose boxes move, merge and adapt. Used by `tests/join_edges_runs.rs` and by the GPU crate's
//! `tests/join_edges_on_the_card.rs`.
#![allow(dead_code)]

use super::equality;
#[path = "join_order.rs"]
pub mod join_order;
pub use join_order::run;

/// A run file, the lines that are tested, and its state's section in the checkpoint.
pub struct File {
    pub name: &'static str,
    pub text: String,
    pub keys: &'static str,
    pub state: &'static str,
}

impl File {
    pub fn without_the_keys(&self) -> String {
        assert_eq!(self.text.matches(self.keys).count(), 1);
        self.text.replace(self.keys, "")
    }
}

/// A hole near the middle of three boxes of `points` points that do not move, for four steps.
pub fn nested(points: usize, formulation: &str, order: usize, keys: &str) -> String {
    let damping = if formulation == "bssn" { "" } else { "[evolution.damping]\nkappa1 = 0.02\n" };
    format!(
        "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = {points}\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n\
         [[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\nspin = [0.0, 0.0, 0.3]\n\
         [gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.4\nformulation = \"{formulation}\"\njoin_order = {order}\n{keys}{damping}\
         [checkpoint]\nkeep_last = true\n[[observe]]\nkind = \"constraints\"\nevery = 0.1\nr_out = 3.0\n"
    )
}

pub fn files() -> Vec<File> {
    let on_nested = |name, formulation, order, keys| File { name, text: nested(25, formulation, order, keys), keys, state: "tree.fields" };
    let other = |name, from: &str, keys: &'static str| {
        let f = join_order::files().into_iter().find(|f| f.name == from).unwrap();
        File { name, text: f.text.replace(join_order::KEY, &format!("{}{keys}", join_order::KEY)), keys, state: f.state }
    };
    vec![
        on_nested("z4c_uncopied_0", "z4c", 4, "join_uncopied = 0\n"),
        on_nested("z4c_uncopied_2", "z4c", 4, "join_uncopied = 2\n"),
        on_nested("ccz4_both", "ccz4", 4, "join_uncopied = 0\njoin_refill = true\n"),
        on_nested("bssn_refill", "bssn", 6, "join_refill = true\n"),
        on_nested("bssn_both", "bssn", 6, "join_uncopied = 0\njoin_refill = true\n"),
        other("moving", "chains", "join_uncopied = 0\njoin_refill = true\n"),
        other("adaptive", "adaptive", "join_refill = true\n"),
        other("boson_star", "boson_star", "join_uncopied = 0\n"),
    ]
}
