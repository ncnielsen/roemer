//! The built-in entries: the run-file tables, initial-data kinds and observers that [`crate::runfile`] and the
//! systems of [`crate::run`] read and make themselves (`build: None`). Their keys are listed for `roemer
//! extensions`, the suggestions for misspelt names and the observers' key checks; the parser checks the built-in
//! tables and initial-data kinds itself, with its messages of earlier releases.

use super::{InitialDataEntry, KeySpec, KeyType, ObserverEntry, Registry, SectionEntry, SystemKind};
use KeyType::*;
use SystemKind::*;

const ALL: &[SystemKind] = &[VacuumTree, PointStar, FluidTree];
const VACUUM: &[SystemKind] = &[VacuumTree];
const FLUIDS: &[SystemKind] = &[PointStar, FluidTree];

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec { name, ty, doc }
}

const GRID: &[KeySpec] = &[
    k("spacing", Number, "coarsest spacing"),
    k("points", Integer, "points per side of a box"),
    k("levels", Integer, "refinement levels (default 1)"),
    k("centre", Vec3, "centre of the boxes"),
    k("boundary", Text, "\"radiative\" or \"periodic\""),
    k("follow", Text, "a puncture number or \"mean\": the boxes follow"),
    k("follow_from", Integer, "first level that follows"),
    k("chains_from", Integer, "first level with one box per object"),
    k("chain_points", Integer, "points per side of a chain's box"),
    k("common_points", Integer, "points of the last single box above the chains"),
    k("adaptive", Bool, "adaptive refinement"),
    k("regrid_every", Integer, ""),
    k("criterion", Text, ""),
    k("threshold", Number, ""),
    k("regrid_from", Integer, ""),
    k("buffer", Integer, ""),
    k("min_box", Integer, ""),
    k("max_box", Integer, ""),
    k("max_boxes", Integer, ""),
    k("efficiency", Number, ""),
    k("puncture_points", Integer, ""),
];
const GAUGE: &[KeySpec] = &[
    k("lapse", Text, "\"1+log\", \"harmonic\", \"frozen\""),
    k("shift", Text, "\"gamma-driver\", \"harmonic\", \"frozen\""),
    k("eta", Number, ""),
    k("kappa1", Number, ""),
    k("kappa2", Number, ""),
    k("initial_lapse", Text, "\"one\" or \"pre-collapsed\""),
    k("scheme", Text, "\"z4c\", \"ccz4\", \"z4cc\", \"bssn\""),
];
const EVOLUTION: &[KeySpec] = &[
    k("t_end", Number, ""),
    k("courant", Number, ""),
    k("dissipation", Number, ""),
    k("dissipation_shift_weight", Number, "c_p, or \"8/3\""),
    k("cowling", Bool, ""),
    k("device", Text, "\"cpu\" or \"gpu\""),
    k("fluid_excision_lapse", Number, "older name of [fluid] excision_lapse"),
];
const FLUID: &[KeySpec] = &[
    k("eos", Text, "\"polytrope\", a built-in name, or a [fluid.eos] table"),
    k("gamma_th", Number, ""),
    k("reconstruction", Text, ""),
    k("riemann", Text, ""),
    k("positivity", Bool, ""),
    k("excision_lapse", Number, ""),
    k("atmosphere", Table, ""),
];

const ID_TABLE: &[KeySpec] = &[k("kind", Text, "")];
const OBSERVE: &[KeySpec] = &[k("kind", Text, ""), k("every", Number, "")];
const PUNCTURES: &[KeySpec] = &[k("puncture", Tables, "mass, position, momentum, spin"), k("solver", Text, "\"finite-difference\" or \"spectral\""), k("n_a", Integer, ""), k("n_b", Integer, ""), k("n_phi", Integer, "")];
const TOV: &[KeySpec] = &[k("k", Number, ""), k("gamma", Number, ""), k("rho_c", Number, ""), k("rho_atm", Number, ""), k("pressure_factor", Number, ""), k("velocity", Number, "")];
const STARS: &[KeySpec] = &[k("gamma", Number, ""), k("rho_atm", Number, ""), k("star", Tables, "k, rho_c, position, velocity")];
const XCTS: &[KeySpec] = &[k("black_hole", Tables, ""), k("star", Table, ""), k("omega", Vec3, ""), k("lapse_at_puncture", Number, ""), k("tolerance", Number, ""), k("initial_gauge", Text, "")];
const LORENE: &[KeySpec] = &[k("file", Text, ""), k("rho_atm", Number, ""), k("initial_gauge", Text, ""), k("star_centre", Tables, "")];

fn sections(r: &mut Registry) -> Result<(), String> {
    let s = |table, keys, systems, doc| SectionEntry { table, keys, systems, gpu: true, doc, build: None };
    r.section(s("grid", GRID, ALL, "the boxes"))?;
    r.section(s("initial_data", ID_TABLE, ALL, "the initial data (kind and its keys)"))?;
    r.section(s("gauge", GAUGE, ALL, "the gauge and the formulation"))?;
    r.section(s("evolution", EVOLUTION, ALL, "time, Courant factor, dissipation, device"))?;
    r.section(s("fluid", FLUID, FLUIDS, "the fluid's numerics and equation of state"))?;
    r.section(s("observe", OBSERVE, ALL, "the observers ([[observe]])"))
}

fn initial_data(r: &mut Registry) -> Result<(), String> {
    let d = |kind, keys, systems, gpu, doc| InitialDataEntry { kind, keys, systems, gpu, doc, build: None };
    r.initial_data(d("flat", &[], VACUUM, true, "flat space"))?;
    r.initial_data(d(
        "punctures",
        PUNCTURES,
        VACUUM,
        true,
        "black holes as punctures (Brill–Lindquist or Bowen–York)",
    ))?;
    r.initial_data(d(
        "tov",
        TOV,
        FLUIDS,
        true,
        "a TOV star",
    ))?;
    r.initial_data(d("stars", STARS, &[FluidTree], true, "moving TOV stars, superposed"))?;
    r.initial_data(d(
        "xcts",
        XCTS,
        ALL,
        true,
        "extended conformal thin sandwich: black holes or a star",
    ))?;
    r.initial_data(d(
        "lorene",
        LORENE,
        FLUIDS,
        true,
        "a binary neutron star imported from LORENE",
    ))
}

fn observers(r: &mut Registry) -> Result<(), String> {
    let doc = |kind: &str| match kind {
        "constraints" => "Hamiltonian and momentum constraints (RMS)",
        "adm" => "ADM mass and angular momentum",
        "horizon" => "apparent horizons",
        "track" => "punctures' or stars' positions",
        "psi4" => "Ψ₄ and the radiated energy",
        "waves" => "Ψ₄ modes at extraction radii",
        "fluid" => "the fluid's central and total values",
        "fields" => "3D output (XDMF + HDF5)",
        "tracers" => "tracer particles",
        _ => "",
    };
    let systems = |kind: &str| match kind {
        "psi4" => VACUUM,
        "fluid" | "tracers" => FLUIDS,
        "waves" | "track" => &[VacuumTree, FluidTree],
        _ => ALL,
    };
    for (kind, keys) in BUILTIN_OBSERVER_KEYS {
        r.observer(ObserverEntry { kind, keys, systems: systems(kind), requires: &[], doc: doc(kind), build: None })?;
    }
    Ok(())
}

/// The built-in observers' keys (those of [`crate::runfile::OBSERVER_KEYS`], with their documentation).
const BUILTIN_OBSERVER_KEYS: [(&str, &[KeySpec]); 9] = [
    ("constraints", &[k("level", Integer, "level (default the finest)"), k("r_in", Number, ""), k("r_out", Number, "")]),
    ("adm", &[k("radius", Number, ""), k("n_theta", Integer, "")]),
    (
        "horizon",
        &[
            k("level", Integer, ""),
            k("puncture", Integer, ""),
            k("r0", Number, ""),
            k("l_max", Integer, ""),
            k("max_separation", Number, ""),
            k("retry_shrink", Number, ""),
            k("centre", Vec3, ""),
            k("fast_below_lapse", Number, ""),
            k("fast_every", Number, ""),
        ],
    ),
    ("track", &[]),
    ("psi4", &[k("radius", Number, ""), k("n_theta", Integer, "")]),
    ("waves", &[k("radii", Numbers, ""), k("l_max", Integer, ""), k("n_theta", Integer, "")]),
    ("fluid", &[]),
    ("fields", &[k("fields", Texts, ""), k("levels", AllOrIntegers, ""), k("stride", Integer, ""), k("precision", Text, ""), k("plane", Text, ""), k("plane_at", Number, "")]),
    (
        "tracers",
        &[
            k("placement", Text, ""),
            k("count", Integer, ""),
            k("rho_min", Number, ""),
            k("box_min", Vec3, ""),
            k("box_max", Vec3, ""),
            k("points", IntegerOrVec3, ""),
            k("positions", Vec3s, ""),
            k("integrate_every", Integer, ""),
            k("unbound", Text, ""),
        ],
    ),
];

/// The built-in registry.
pub(super) fn registry() -> Registry {
    let mut r = Registry::empty();
    sections(&mut r).and_then(|_| initial_data(&mut r)).and_then(|_| observers(&mut r)).expect("the built-in entries are distinct");
    r
}
