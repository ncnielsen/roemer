//! Cauchy-characteristic extraction (roadmap 2m, release 0.12): gravitational waves at future null infinity from a
//! characteristic evolution outward from a worldtube, fed by the Cauchy evolution.

pub mod complex;
pub mod swsh;
pub mod analytic;
pub mod boundary;
pub mod equations;
pub mod evolve;
pub mod memory;
pub mod radial;
pub mod worldtube;

#[cfg(test)]
mod tests;
pub mod cli;
pub mod observer;
