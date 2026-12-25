//! The fluid's options: one value that sets up every fluid, the point fluid of one level
//! ([`crate::hydro::fluid3d::Fluid3d`]), the cell fluid of a box ([`crate::hydro::fluid_cells::CellFluid`]) and the refined fluid
//! ([`crate::hydro::fluid_tree::FluidTree`]).
//!
//! ```
//! use numerical_relativity::hydro::eos::GammaLaw;
//! use numerical_relativity::hydro::fluid3d::FailedRecovery;
//! use numerical_relativity::hydro::fluid_options::FluidOptions;
//! use numerical_relativity::hydro::fluid_scheme::{Reconstruction, Riemann};
//!
//! // the equation of state and the atmosphere's density are the physics; everything else has a default
//! let opts = FluidOptions::new(GammaLaw::new(2.0), 1e-10)
//!     .with_reconstruction(Reconstruction::WenoZ)
//!     .with_riemann(Riemann::Hllc)
//!     .with_failed_recovery(FailedRecovery::KeepDensity);
//! assert_eq!(opts.scheme.ghost(), 4);
//! ```
//!
//! What it holds: the equation of state ([`crate::hydro::eos::Eos`]: the Γ-law, a piecewise polytrope with a thermal part,
//! or a table), the atmosphere's density ρ_atm and its treatment ([`Atmosphere`], the failed recovery's included),
//! the numerics at the faces ([`FluidScheme`]: reconstruction, Riemann solver, positivity limiter) and the refined
//! fluid's prolongation ([`Prolongation`]). The defaults are MC, HLLE,
//! no limiter, the atmosphere of [`Atmosphere::default`] (a failed recovery reset to the
//! atmosphere; run files default to keeping D) and the minmod prolongation (run files default to MC).
//!
//! What it does not hold: the magnetic field, the neutrino leakage and the M1 radiation are switched on after the
//! construction (`FluidTree::enable_mhd`, `enable_leakage`, `enable_m1`), since they need the fluid already set up
//! (the vector potential from the pressure at the edges, optical depths from sweeps over the levels); the
//! hydro-excision is set while the run goes (`set_excision`, from the horizon found); the spacetime's evolution
//! (Z4c parameters, dissipation, Cowling) is the refined fluid's own argument.

use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::{Atmosphere, FailedRecovery};
use crate::hydro::fluid_scheme::{FaceMetric, FluidScheme, Reconstruction, Riemann};
pub use crate::hydro::fluid_cells::Prolongation;

/// The options of a fluid: equation of state, atmosphere, numerical scheme (module docs).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FluidOptions {
    /// The equation of state.
    pub eos: Eos,
    /// The atmosphere's density ρ_atm (the floor; with [`Atmosphere::profile`] its value at the centre).
    pub rho_atm: f64,
    /// The atmosphere's treatment (threshold, the failed recovery's fallbacks, profile, pressure floor).
    pub atmosphere: Atmosphere,
    /// The numerics at the faces: reconstruction, Riemann solver, positivity limiter.
    pub scheme: FluidScheme,
    /// The prolongation of the refined fluid ([`Prolongation`]: the ghost cells of a refined box, the cells a box
    /// gains when it moves). The default here is minmod; run files default to MC
    /// (`[fluid] prolongation`).
    pub prolongation: Prolongation,
}

impl FluidOptions {
    /// The equation of state `eos` with the atmosphere's density `rho_atm`; the atmosphere's treatment and the scheme
    /// at their defaults.
    pub fn new(eos: impl Into<Eos>, rho_atm: f64) -> Self {
        Self { eos: eos.into(), rho_atm, atmosphere: Atmosphere::default(), scheme: FluidScheme::default(), prolongation: Prolongation::default() }
    }

    /// With the equation of state `eos`.
    pub fn with_eos(self, eos: impl Into<Eos>) -> Self {
        Self { eos: eos.into(), ..self }
    }

    /// With the atmosphere's density `rho_atm`.
    pub fn with_rho_atm(self, rho_atm: f64) -> Self {
        Self { rho_atm, ..self }
    }

    /// With the atmosphere's treatment `atmosphere`.
    pub fn with_atmosphere(self, atmosphere: Atmosphere) -> Self {
        Self { atmosphere, ..self }
    }

    /// With the failed recovery's treatment `failed_recovery` (the rest of the atmosphere as it is).
    pub fn with_failed_recovery(mut self, failed_recovery: FailedRecovery) -> Self {
        self.atmosphere.failed_recovery = failed_recovery;
        self
    }

    /// With the numerical scheme `scheme`.
    pub fn with_scheme(self, scheme: FluidScheme) -> Self {
        Self { scheme, ..self }
    }

    /// With the reconstruction `reconstruction` (the rest of the scheme as it is).
    pub fn with_reconstruction(mut self, reconstruction: Reconstruction) -> Self {
        self.scheme.reconstruction = reconstruction;
        self
    }

    /// With the Riemann solver `riemann`.
    pub fn with_riemann(mut self, riemann: Riemann) -> Self {
        self.scheme.riemann = riemann;
        self
    }

    /// With the metric at the faces `face_metric`.
    pub fn with_face_metric(mut self, face_metric: FaceMetric) -> Self {
        self.scheme.face_metric = face_metric;
        self
    }

    /// The option set here, by its run-file name, that only the processor's fluid without a magnetic field can do; None
    /// without one. The cards and the magnetic field refuse it by this name.
    pub fn processor_only(&self) -> Option<&'static str> {
        processor_only(&self.scheme, &self.atmosphere)
    }

    /// With the prolongation `prolongation` of the refined fluid.
    pub fn with_prolongation(self, prolongation: Prolongation) -> Self {
        Self { prolongation, ..self }
    }

    /// With the positivity-preserving flux limiter on or off.
    pub fn with_positivity(mut self, positivity: bool) -> Self {
        self.scheme.positivity = positivity;
        self
    }
}

/// [`FluidOptions::processor_only`] of a scheme and an atmosphere's treatment.
pub(crate) fn processor_only(scheme: &FluidScheme, atmosphere: &Atmosphere) -> Option<&'static str> {
    if scheme.face_metric != FaceMetric::Mean {
        Some("[fluid] face_metric = \"four_point\"")
    } else if atmosphere.cold_k.is_some() {
        Some("[fluid.atmosphere] cold_k")
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::eos::GammaLaw;

    #[test]
    fn the_builders_set_one_option_each() {
        let base = FluidOptions::new(GammaLaw::new(2.0), 1e-10);
        assert_eq!(base.atmosphere, Atmosphere::default());
        assert_eq!((base.prolongation, base.with_prolongation(Prolongation::Mc).prolongation), (Prolongation::Minmod, Prolongation::Mc));
        assert_eq!(base.scheme, FluidScheme::default());
        let o = base.with_reconstruction(Reconstruction::Mp5).with_riemann(Riemann::Hllc).with_positivity(true).with_failed_recovery(FailedRecovery::KeepDensity).with_rho_atm(1e-12);
        assert_eq!(o.scheme, FluidScheme { reconstruction: Reconstruction::Mp5, riemann: Riemann::Hllc, positivity: true, face_metric: FaceMetric::Mean });
        assert_eq!(o.atmosphere, Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() });
        assert_eq!((o.rho_atm, o.eos), (1e-12, Eos::GammaLaw(GammaLaw { gamma: 2.0 })));
        let atm = Atmosphere { threshold: 10.0, profile: Some((6.0, 2.0)), ..Atmosphere::default() };
        assert_eq!(base.processor_only(), None);
        assert_eq!(base.with_face_metric(FaceMetric::FourPoint).processor_only(), Some("[fluid] face_metric = \"four_point\""));
        assert_eq!(base.with_atmosphere(Atmosphere { cold_k: Some(100.0), ..atm }).processor_only(), Some("[fluid.atmosphere] cold_k"));
        assert_eq!(base.with_atmosphere(atm).with_scheme(o.scheme).with_eos(GammaLaw::new(5.0 / 3.0)).atmosphere, atm);
    }
}
