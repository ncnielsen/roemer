//! # numerical-relativity-light
//!
//! The rotating-light study (`docs/plan.md`): light that brings as much rotation as a black hole can hold, or more,
//! collapsing in three dimensions. Its software is a set of pieces of Roemer's format-2 run files, registered by the
//! extension [`extension::Light`] (`roemer` built with `--features light`):
//!
//! - `[initial_data] kind = "light_pulse"` ([`pulse`]): the focusing pulse with the knob κ, constraints solved on
//!   two grids and blended;
//! - `[light]` ([`light`]): Maxwell on every box, with or without damped divergence cleaning;
//! - observers ([`observers`]): `light_budget`, `light_centre`, `trapped`, `em_constraints`, `negative_lapse`.
//!
//! Everything runs on the processor and the GPU (equal bit for bit), checkpoints and resumes like any run.

pub mod extension;
pub mod light;
pub mod observers;
pub mod packet;
pub mod pulse;
pub mod trapped;
pub mod tree;
