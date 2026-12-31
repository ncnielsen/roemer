//! The tests of `examples/stationary_trumpet.rs`, which `cargo test` does not run where they stand: the formulas of the stationary 1+log slice
//! (Hannam et al. 2008, arXiv:0804.0628), and the slice that stays as it is in an evolution.
//!
//! `cargo test --release -p roemer-gpu --test stationary_trumpet` (with `-- --ignored --nocapture`: the runs of the comparison, on a card)
#[allow(dead_code)]
#[path = "../examples/stationary_trumpet.rs"]
mod example;
