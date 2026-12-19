//! Measuring: apparent horizons with their spin and multipoles ([`horizon`]); Ψ₄ and its modes on spheres
//! ([`psi4`], [`sphere`], [`waveforms`]); energy and angular-momentum fluxes ([`flux`]) and the wave-zone
//! radiation of linearised gravity ([`radiation`]); 3D output for ParaView and VisIt ([`fields_output`]). The
//! Hamiltonian and momentum constraints and the ADM mass are methods of [`crate::spacetime::z4c_grid::Z4cGrid`].

pub mod fields_output;
pub mod flux;
pub mod horizon;
pub mod psi4;
pub mod radiation;
pub mod sphere;
pub mod waveforms;
