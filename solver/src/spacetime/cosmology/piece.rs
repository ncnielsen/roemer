//! The registry's entries of cosmology: the initial-data kinds `curvature_perturbation`,
//! `curvature_bump` and `flrw`, the table `[cosmology]` and the observers `flrw` and `gw_spectrum`, all on the system
//! [`SystemKind::Cosmology`] ([`super::run`]). Built in (as the fundamental fields): the radiation fluid and its GPU
//! kernels live in the core crates, and every program reads these files without a list of extensions. The built-in
//! observer `constraints` is measured on the periodic box by the cosmology system itself.

use crate::run::registry::{InitialDataEntry, KeySpec, KeyType, ObserverEntry, Registry, Start, SystemKind};

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec::new(name, ty).doc(doc)
}

const COSMOLOGY: &[SystemKind] = &[SystemKind::Cosmology];

const H0: KeySpec = k("h0", KeyType::Number, "H₀, the Hubble rate at τ_ini = 1/H₀ (a_ref = 1 there)").required().above(0.0).unit("1/L");
pub(super) const CURVATURE: &[KeySpec] = &[
    H0,
    k("a_zeta", KeyType::Number, "A_ζ, the integrated amplitude of the lognormal spectrum").required().from(0.0),
    k("sigma", KeyType::Number, "σ_ζ, its logarithmic width").or(0.05).above(0.0),
    k("k_star", KeyType::Number, "k⋆, its peak").required().above(0.0).unit("1/L"),
    k("seed", KeyType::Integer, "the realization; each mode is drawn from the seed and its wave vector").required(),
];
pub(super) const BUMP: &[KeySpec] = &[
    H0,
    k("amplitude", KeyType::Number, "A of ζ = A exp(−r²/(2w²)) about the box's centre").required(),
    k("width", KeyType::Number, "w, comoving").required().above(0.0).unit("L"),
];
pub(super) const FLRW: &[KeySpec] = &[H0];
/// Register the cosmological pieces (from [`crate::run::registry::builtin`]).
pub fn register(r: &mut Registry) -> Result<(), String> {
    r.initial_data(InitialDataEntry {
        kind: "curvature_perturbation",
        keys: CURVATURE,
        systems: COSMOLOGY,
        gpu: true,
        start: Start::Own,
        doc: "a radiation universe with a Gaussian curvature perturbation ζ (lognormal spectrum), long-wavelength CMC data",
        build: Some(|t| Ok(Box::new(super::run::CosmoData::from_table(t, "curvature_perturbation")?))),
    })?;
    r.initial_data(InitialDataEntry {
        kind: "curvature_bump",
        keys: BUMP,
        systems: COSMOLOGY,
        gpu: true,
        start: Start::Own,
        doc: "a radiation universe with a compact curvature perturbation ζ = A exp(−r²/(2w²)), long-wavelength data (for the FLRW exterior)",
        build: Some(|t| Ok(Box::new(super::run::CosmoData::from_table(t, "curvature_bump")?))),
    })?;
    r.initial_data(InitialDataEntry {
        kind: "flrw",
        keys: FLRW,
        systems: COSMOLOGY,
        gpu: true,
        start: Start::Own,
        doc: "the homogeneous radiation-dominated FLRW universe",
        build: Some(|t| Ok(Box::new(super::run::CosmoData::from_table(t, "flrw")?))),
    })?;
    r.observer(ObserverEntry {
        kind: "flrw",
        keys: &[],
        systems: COSMOLOGY,
        requires: &[],
        doc: "the proper-volume scale factor, Hubble rate, lapse and density against the FLRW reference",
        build: Some(super::run::build_flrw),
    })?;
    Ok(r.observer(ObserverEntry {
        kind: "gw_spectrum",
        keys: &[],
        systems: COSMOLOGY,
        requires: &[],
        doc: "Ω_GW(k): the metric estimator, and the Ã_ij variant in its series ending in _at",
        build: Some(super::run::build_gw_spectrum),
    })?)
}
