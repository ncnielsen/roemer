//! # Roemer
//!
//! Roemer is open-source numerical relativity in Rust: black holes, neutron stars and gravitational waves, on the
//! processor or on NVIDIA and AMD graphics cards, every GPU result verified to be
//! computationally equivalent to the processor's (identical to the last bit;
//! <https://numericalsolution.com>). The name honours Ole Rømer, who first measured the speed of light (1676).
//!
//! This crate is the program `roemer` (`cargo install roemer`; run files, resumable queues, checks, format
//! conversion) and a facade: it re-exports the core crate [`numerical_relativity`] unchanged, so
//! `roemer::run::simulation::Simulation` and `numerical_relativity::run::simulation::Simulation` are the same item. Its version
//! always equals the core crate's. The program's library is [`cli`] (feature `cli`, on by default; it brings in the
//! GPU crate `roemer-gpu`); `roemer cluster …`, runs on several machines, is the
//! feature `cluster`, also on by default. For the bare library facade, without
//! the program, the cluster and the GPU crate:
//!
//! ```toml
//! roemer = { version = "0.16", default-features = false }
//! ```
#![doc(html_logo_url = "https://numericalsolution.com/img/roemer/roemer-mark.svg", html_favicon_url = "https://numericalsolution.com/img/roemer/roemer-mark.ico")]

pub use numerical_relativity::*;

pub mod extension;

#[cfg(feature = "cli")]
pub mod cli;
#[cfg(feature = "cluster")]
mod cluster;

/// The guide's extension chapter, its Rust examples compiled by `cargo test --doc`.
#[cfg(all(doctest, feature = "cli"))]
mod guide_examples {
    #[doc = include_str!("../../docs/guide/src/extensions.md")]
    mod extensions {}
}
