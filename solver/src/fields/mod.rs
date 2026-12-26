//! Fields as matter: Maxwell's equations on a curved slice ([`maxwell`]), the complex scalar field of boson stars
//! ([`complex_scalar`]) and the complex massive vector (Proca) field of Proca stars ([`proca`]), also as a test field round a Kerr hole ([`superradiance`]). The real scalar
//! field and the built-in Maxwell matter are in [`crate::spacetime::matter`].

pub mod complex_scalar;
pub mod maxwell;
pub mod proca;
internals! {
    mod superradiance;
    mod superradiance_layout;
}

#[cfg(test)]
mod wave_tests;
