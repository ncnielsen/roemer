//! The built-in entries: the run-file tables, initial-data kinds and observers of the program, each with its rows of the table of keys
//! ([`super::table`]). Those with `build: None` are read by [`crate::run::runfile`] and made by the systems of [`crate::run`]
//! themselves. The generalized harmonic system and scalar–Gauss–Bonnet gravity have registries of their own ([`gh`], [`sgb`]):
//! their run files have other tables and kinds.
//!
//! FUKA's binary-neutron-star data (`kind = "fuka"`) are a built-in entry with a build function too, run by
//! the fluid systems on LORENE's import path ([`imported`]).
//!
//! The fundamental fields ([`fields`]: boson stars, Proca stars and their `noether` observer) are built-in
//! entries *with* build functions: they go through the same path as an extension's pieces (the parser keeps their
//! tables as `InitialDataSpec::Other`, the runner builds them), and they are built in rather than an extension because
//! every program, the
//! Python module and `roemer cluster` should read these files without a list of extensions.

use super::table::*;
use super::{InitialDataEntry, KeySpec, ObserverEntry, Registry, SectionEntry, Start, SystemKind};
use std::sync::OnceLock;
use SystemKind::*;

const ALL: &[SystemKind] = &[VacuumTree, PointStar, FluidTree];
const VACUUM: &[SystemKind] = &[VacuumTree];
const FLUIDS: &[SystemKind] = &[PointStar, FluidTree];

fn sections(r: &mut Registry) -> Result<(), String> {
    let s = |table, keys, systems, doc| SectionEntry { table, keys, systems, doc, build: None, matter: None };
    r.section(s("grid", GRID, ALL, "the boxes"))?;
    r.section(s("initial_data", ID_TABLE, ALL, "the initial data (kind and its keys)"))?;
    r.section(s("boundary", BOUNDARY, ALL, "the outer edge"))?;
    r.section(s("gauge", GAUGE, ALL, "the gauge and the initial gauge"))?;
    r.section(s("evolution", EVOLUTION, ALL, "time, Courant factor, dissipation, the formulation and its damping"))?;
    r.section(s("device", DEVICE, ALL, "where the run is computed (not part of the checkpoint identity)"))?;
    r.section(s("checkpoint", CHECKPOINT, ALL, "how often the state is saved, and what a completed run keeps (not part of the checkpoint identity)"))?;
    r.section(s("fluid", FLUID, FLUIDS, "the fluid's numerics and equation of state"))?;
    r.section(s("complex_scalar", COMPLEX_SCALAR, VACUUM, "the equation of the complex scalar field"))?;
    Ok(r.section(s("observe", OBSERVE, ALL, "the observers ([[observe]])"))?)
}

fn initial_data(r: &mut Registry) -> Result<(), String> {
    let d = |kind, keys, systems, doc| {
        let start = if kind == "xcts" || kind == "lorene" { Start::Data } else if systems == VACUUM { Start::Chosen } else { Start::Own };
        InitialDataEntry { kind, keys, systems, start, doc, build: None }
    };
    r.initial_data(d("flat", &[], VACUUM, "flat space"))?;
    r.initial_data(d(
        "punctures",
        PUNCTURES,
        VACUUM,
        "black holes as punctures (Brill–Lindquist or Bowen–York)",
    ))?;
    r.initial_data(d(
        "tov",
        TOV,
        FLUIDS,
        "a TOV star",
    ))?;
    r.initial_data(d("stars", STARS, &[FluidTree], "moving TOV stars, superposed"))?;
    r.initial_data(d(
        "xcts",
        XCTS,
        ALL,
        "extended conformal thin sandwich: black holes or a star",
    ))?;
    Ok(r.initial_data(d(
        "lorene",
        LORENE,
        FLUIDS,
        "a binary neutron star imported from LORENE",
    ))?)
}

fn observers(r: &mut Registry) -> Result<(), String> {
    let kinds: [(&'static str, &'static [KeySpec], &'static [SystemKind], &'static str); 10] = [
        ("constraints", CONSTRAINTS, ALL, "Hamiltonian and momentum constraints (RMS)"),
        ("adm", ADM, ALL, "ADM mass and angular momentum"),
        ("horizon", HORIZON, ALL, "apparent horizons"),
        ("track", &[], &[VacuumTree, FluidTree], "punctures' or stars' positions"),
        ("psi4", PSI4, VACUUM, "Ψ₄ and the radiated energy"),
        ("waves", WAVES, &[VacuumTree, FluidTree], "Ψ₄ modes at extraction radii"),
        ("fluid", &[], FLUIDS, "the fluid's central and total values"),
        ("fields", FIELDS, ALL, "3D output (XDMF + HDF5)"),
        ("tracers", TRACERS, FLUIDS, "tracer particles"),
        ("magnetic", &[], &[FluidTree], "the magnetic field: E_mag, div B, max |B| ([fluid.magnetic])"),
    ];
    for (kind, keys, systems, doc) in kinds {
        r.observer(ObserverEntry { kind, keys, systems, requires: &[], doc, build: None })?;
    }
    Ok(())
}

/// The tables, kinds of initial data and observers of a system with a reader of its own.
type Pieces = [(&'static str, &'static [KeySpec], &'static str)];

fn of_system(system: &'static [SystemKind], tables: &Pieces, data: &Pieces, observers: &Pieces) -> Registry {
    let mut r = Registry::empty();
    let mut all = || {
        for &(table, keys, doc) in tables {
            r.section(SectionEntry { table, keys, systems: system, doc, build: None, matter: None })?;
        }
        for &(kind, keys, doc) in data {
            r.initial_data(InitialDataEntry { kind, keys, systems: system, start: Start::Own, doc, build: None })?;
        }
        for &(kind, keys, doc) in observers {
            r.observer(ObserverEntry { kind, keys, systems: system, requires: &[], doc, build: None })?;
        }
        Ok::<_, crate::Error>(())
    };
    all().expect("the built-in entries are distinct");
    r
}

/// What a run file of the generalized harmonic system can name (`[evolution] formulation = "gh"`).
pub(crate) fn gh() -> &'static Registry {
    static R: OnceLock<Registry> = OnceLock::new();
    R.get_or_init(|| {
        use super::table::gh::*;
        of_system(
            &[Ext("gh")],
            &[
                ("grid", GRID, "the boxes"),
                ("initial_data", ID_TABLE, "the initial data (kind and its keys)"),
                ("boundary", BOUNDARY, "the outer edge"),
                ("gauge", GAUGE, "the gauge source"),
                ("evolution", EVOLUTION, "time, Courant factor, dissipation and the constraint damping"),
                ("excision", EXCISION, "the sphere cut out inside the horizon; needed by a black hole"),
                ("device", DEVICE, "where the run is computed. It takes one card: `gpus` can only be 1, and the keys that share a run between cards or computers are refused"),
                ("checkpoint", CHECKPOINT, "how often the state is saved, and what a completed run keeps"),
                ("observe", OBSERVE, "the observers ([[observe]])"),
            ],
            &[
                ("flat", &[], "flat space"),
                ("kerr_schild", KERR_SCHILD, "a black hole in Kerr–Schild coordinates"),
                ("harmonic_schwarzschild", HARMONIC_SCHWARZSCHILD, "a black hole without spin in harmonic coordinates: its horizon is at radius M, not 2M"),
                ("gauge_wave", WAVE, "the gauge wave, a test"),
                ("linear_wave", WAVE, "a linear wave, a test"),
            ],
            &[
                ("constraints", &[], "the constraints outside the horizon"),
                ("horizon", &[], "the apparent horizon, on the finest box"),
                ("metric_error", METRIC_ERROR, "the metric against the exact solution, over a shell about the black hole"),
            ],
        )
    })
}

/// What a run file of scalar–Gauss–Bonnet gravity can name (`system = "scalar_gauss_bonnet"`).
pub(crate) fn sgb() -> &'static Registry {
    static R: OnceLock<Registry> = OnceLock::new();
    R.get_or_init(|| {
        use super::table::sgb::*;
        of_system(
            &[Ext("sgb")],
            &[
                ("grid", GRID, "the boxes, about the origin"),
                ("initial_data", ID_TABLE, "the initial data (kind and its keys)"),
                ("scalar_gauss_bonnet", THEORY, "the theory: the scalar's coupling, and where it is switched off"),
                ("boundary", BOUNDARY, "the outer edge"),
                ("gauge", GAUGE, "the modified harmonic gauge"),
                ("evolution", EVOLUTION, "time, Courant factor, dissipation and the constraint damping"),
                ("excision", EXCISION, "the sphere cut out inside the horizon"),
                ("device", DEVICE, "where the run is computed. It takes one card: `gpus` can only be 1, and the keys that share a run between cards or computers are refused"),
                ("checkpoint", CHECKPOINT, "how often the state is saved, and what a completed run keeps"),
                ("observe", OBSERVE, "the observers ([[observe]])"),
            ],
            &[("kerr_schild", KERR_SCHILD, "a black hole at rest at the origin, without a scalar")],
            &[
                ("horizon", &[], "the scalar on the horizon, its area, masses and angular momentum"),
                ("constraints", &[], "the constraint C_a on the finest box outside the horizon"),
                ("fields", FIELDS, "3D output (XDMF + HDF5)"),
            ],
        )
    })
}

/// The built-in registry.
pub(super) fn registry() -> Registry {
    let mut r = Registry::empty();
    sections(&mut r)
        .and_then(|_| initial_data(&mut r))
        .and_then(|_| observers(&mut r))
        .and_then(|_| fields(&mut r))
        .and_then(|_| imported(&mut r))
        .and_then(|_| crate::hydro::neutrinos::piece::register(&mut r))
        .and_then(|_| crate::spacetime::cosmology::piece::register(&mut r))
        .and_then(|_| crate::cce::observer::register(&mut r))
        .expect("the built-in entries are distinct");
    r
}

/// The fundamental fields: `kind = "boson_star"` (the complex scalar field of
/// [`crate::fields::complex_scalar`] on every box, [`crate::initial_data::boson_star::BosonStarSpec`]), `kind = "proca_star"` (the Proca
/// field of [`crate::fields::proca`], [`crate::fields::proca::star::ProcaStarSpec`]) and the observer `noether` of either. On refinement
/// boxes of vacuum spacetime, on the processor and the GPU.
fn fields(r: &mut Registry) -> Result<(), String> {
    r.initial_data(InitialDataEntry {
        kind: "boson_star",
        keys: BOSON_STAR,
        systems: VACUUM,
        start: Start::Own,
        doc: "boson stars of a complex scalar field: solved, boosted and superposed",
        build: Some(|t| Ok(Box::new(crate::initial_data::boson_star::BosonStarSpec::from_table(t)?))),
    })?;
    r.initial_data(InitialDataEntry {
        kind: "proca_star",
        keys: PROCA_STAR,
        systems: VACUUM,
        start: Start::Own,
        doc: "Proca stars of a complex massive vector field: solved, boosted and superposed",
        build: Some(|t| Ok(Box::new(crate::fields::proca::star::ProcaStarSpec::from_table(t)?))),
    })?;
    Ok(r.observer(ObserverEntry {
        kind: "noether",
        keys: &[],
        systems: VACUUM,
        requires: &["boson_star", "proca_star"],
        doc: "the Noether charge of the complex scalar field (N, max |φ|) or the Proca field (Q, max |Φ|)",
        build: Some(noether),
    })?)
}

/// The `noether` observer: t, the Noether charge on the boxes and the field's largest amplitude.
struct Noether {
    proca: bool,
}

impl crate::run::Observer for Noether {
    fn observe(&mut self, cx: &mut crate::run::ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let r = cx.view.sampler().and_then(|s| s.tree).ok_or("noether observes refinement boxes")?;
        Ok(Some(if self.proca {
            vec![cx.t, crate::fields::proca::noether_charge_tree(r), crate::fields::proca::max_abs_phi_tree(r)]
        } else {
            vec![cx.t, crate::fields::complex_scalar::noether_charge_tree(r), crate::fields::complex_scalar::max_amplitude_tree(r)]
        }))
    }
}

fn noether(a: &super::ObserverArgs) -> crate::Result<super::BuiltObserver> {
    let proca = matches!(&a.rf.initial_data, crate::run::runfile::InitialDataSpec::Other { kind, .. } if kind == "proca_star");
    let columns = if proca { ["t", "Q", "max_abs_Phi"] } else { ["t", "N", "max_abs_phi"] };
    Ok(super::BuiltObserver { columns: columns.iter().map(|c| c.to_string()).collect(), observer: Box::new(Noether { proca }) })
}

/// Imported binary-neutron-star data from FUKA ([`crate::initial_data::fuka`]): `kind = "fuka"`, an entry with a build
/// function ([`crate::initial_data::fuka::FukaImport`]: the stars' centres as its positions, so that chains of boxes are laid out
/// about them and follow them), evolved by the fluid systems on LORENE's import path (one level, or refined with
/// fixed boxes or boxes that follow the stars), on the processor and the GPU. And a single black hole from FUKA
/// ([`crate::initial_data::fuka_hole`]): `kind = "fuka_hole"`, vacuum.
fn imported(r: &mut Registry) -> Result<(), String> {
    r.initial_data(InitialDataEntry {
        kind: crate::initial_data::fuka_hole::FUKA_HOLE,
        keys: FUKA_HOLE,
        systems: VACUUM,
        start: Start::Data,
        doc: "a single black hole imported from FUKA (evaluated by fuka-export), its inside filled smoothly",
        build: Some(|t| Ok(Box::new(crate::initial_data::fuka_hole::HoleSpec::from_table(t)?))),
    })?;
    Ok(r.initial_data(InitialDataEntry {
        kind: crate::initial_data::fuka::KIND,
        keys: FUKA,
        systems: FLUIDS,
        start: Start::Data,
        doc: "a binary neutron star imported from FUKA (evaluated by fuka-export), checked against the evolution's equation of state",
        build: Some(|t| Ok(Box::new(crate::initial_data::fuka::FukaImport::from_table(t)?))),
    })?)
}
