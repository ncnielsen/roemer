//! Cauchy-characteristic extraction: gravitational waves at future null infinity from a
//! characteristic evolution outward from a worldtube, fed by the Cauchy evolution.

pub mod complex;
pub mod swsh;
pub mod analytic;
pub mod boundary;
pub mod energy;
pub mod equations;
pub mod evolve;
pub mod memory;
pub mod radial;
pub mod worldtube;

#[cfg(test)]
mod tests;
#[cfg(test)]
mod high_mode_tests;
#[cfg(test)]
mod state_filter_tests;
pub mod cli;
pub mod observer;
