//! # Roemer
//!
//! Roemer is open-source numerical relativity in Rust: black holes, neutron stars and gravitational waves, on the
//! processor or on NVIDIA and AMD graphics cards, every GPU result verified to the last bit
//! (<https://numericalsolution.com>). The name honours Ole Rømer, who first measured the speed of light (1676).
//!
//! This crate is a facade: it re-exports the core crate [`numerical_relativity`] unchanged, so
//! `roemer::simulation::Simulation` and `numerical_relativity::simulation::Simulation` are the same item. Its version always equals the
//! core crate's. The GPU backend, the command-line runner and the other parts keep their own crates
//! (`numerical-relativity-gpu`, `nr-run`, …).
#![doc(html_logo_url = "https://numericalsolution.com/img/roemer/roemer-mark.svg", html_favicon_url = "https://numericalsolution.com/img/roemer/roemer-mark.ico")]

pub use numerical_relativity::*;
