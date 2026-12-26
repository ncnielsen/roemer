//! The built-in entries: the run-file tables, initial-data kinds and observers that [`crate::run::runfile`] and the
//! systems of [`crate::run`] read and make themselves (`build: None`). Their keys are listed for `roemer
//! extensions`, the suggestions for misspelt names and the observers' key checks; the parser checks the built-in
//! tables and initial-data kinds itself, with its own messages.
//!
//! FUKA's binary-neutron-star data (`kind = "fuka"`) are a built-in entry with a build function too, run by
//! the fluid systems on LORENE's import path ([`imported`]).
//!
//! The fundamental fields ([`fields`]: boson stars, Proca stars and their `noether` observer) are built-in
//! entries *with* build functions: they go through the same path as an extension's pieces (the parser keeps their
//! tables as `InitialDataSpec::Other`, the runner builds them), and they are built in rather than an extension because
//! their matter lives in the core crates, where the GPU crate's `builtin_gpu_matter` knows it, and every program, the
//! Python module and `roemer cluster` should read these files without a list of extensions.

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
    k("chains", Table, "[grid.chains]: from (first level with one box per object), points, common_points"),
    k("adaptive", Table, "[grid.adaptive]: adaptive refinement (every, criterion, threshold, from, buffer, min_box, max_box, max_boxes, efficiency, puncture_points)"),
];
const GAUGE: &[KeySpec] = &[
    k("lapse", Text, "\"1+log\", \"harmonic\", \"frozen\""),
    k("shift", Text, "\"gamma-driver\", \"harmonic\", \"frozen\""),
    k("eta", Number, ""),
    k("initial", Text, "\"one\", \"pre-collapsed\" or \"from-data\" (xcts, lorene, fuka, fuka_hole: the default)"),
];
const EVOLUTION: &[KeySpec] = &[
    k("t_end", Number, ""),
    k("courant", Number, ""),
    k("dissipation", Number, ""),
    k("dissipation_shift_weight", Number, "c_p, or \"8/3\""),
    k("cowling", Bool, ""),
    k("formulation", Text, "\"z4c\", \"ccz4\", \"z4cc\", \"bssn\""),
    k("damping", Table, "[evolution.damping]: kappa1, kappa2, divide_by_lapse"),
    k("impose_algebraic_constraints", Bool, "det(conformal metric) = 1 and trace(conformal A) = 0 after every step (default false)"),
    k("ricci_gamma", Text, "z4c: which Gamma stands without a derivative in the conformal Ricci tensor, \"evolved\" (default) or \"from-metric\" (as published)"),
    k("dissipation_weight", Text, "\"one\" (default), \"sqrt-chi\": the dissipation's strength times sqrt(chi) at each point"),
    k("outer_edge", Text, "open boxes: \"interior-rate\" (default), the Sommerfeld condition with the interior's own rate of change, or \"sommerfeld\", the condition alone"),
    k("join_order", Integer, "runs without a fluid on refined levels: points per axis of the interpolation that fills a finer box from its parent, 4 (default) or 6"),
];
const DEVICE: &[KeySpec] = &[
    k("kind", Text, "\"cpu\" or \"gpu\""),
    k("ram_expansion", Text, "RAM expansion, \"auto\" or false (default): stars on refinement trees on the GPU with the work arrays pooled and the coarse boxes in host memory when the tree does not fit the card"),
    k("memory_budget_gb", Number, "with ram_expansion: the card's memory to plan the tree for instead of its free memory less 1 GB"),
    k("gpus", Any, "black holes, boson and Proca stars, light: a number of cards, \"all\", or a list of card numbers; default 1"),
    k("computers", Any, "black holes and Maxwell fields: the address and port of another computer whose cards take part (`roemer assist` there), as [\"192.168.1.2:4040\"]"),
    k("block_points", Integer, "black holes, boson and Proca stars, light: about how many points per side a block has; default: chosen"),
    k("machine", Any, "runs on several cards: a file with the numbers of cards and connections, or tables with some of them; default: measured"),
];
const CHECKPOINT: &[KeySpec] = &[k("keep_last", Bool, "true: a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (roemer run --from)")];
const FLUID: &[KeySpec] = &[
    k("eos", Text, "\"polytrope\", a built-in name, or a [fluid.eos] table"),
    k("gamma_th", Number, ""),
    k("reconstruction", Text, ""),
    k("riemann", Text, ""),
    k("positivity", Bool, ""),
    k("face_metric", Text, "the metric at the cells' faces: \"mean\" of two cells; \"four_point\"; \"from_points\", which also changes the metric in the cells and the stress-energy (the last two: processor only)"),
    k("excision_lapse", Number, ""),
    k("atmosphere", Table, "[fluid.atmosphere]: rho_atm, threshold, reset_below, cold_below, pressure_floor, profile, failed_recovery"),
    k("mhd", Bool, "the magnetic field (ideal GRMHD)"),
    k("a_b", Number, "the field's amplitude"),
    k("b_max", Number, "... or the largest |B|"),
    k("e_mag", Number, "... or the magnetic energy"),
    k("p_cut", Number, "P_cut / central pressure (0.04)"),
    k("n_s", Number, "the potential's exponent (2)"),
    k("xi", Number, "the gauge damping (1.5/dt)"),
    k("w_max", Number, "the recovery's Lorentz-factor cap (10)"),
    k("p_limits", Bool, "IllinoisGRMHD's pressure limits (true)"),
    k("a_outer", Text, "\"extrapolate\", \"gradient\" or \"fixed\""),
];

const ID_TABLE: &[KeySpec] = &[k("kind", Text, "")];
const OBSERVE: &[KeySpec] = &[k("kind", Text, ""), k("every", Number, "")];
const PUNCTURES: &[KeySpec] = &[k("puncture", Tables, "mass, position, momentum, spin"), k("solver", Text, "\"finite-difference\" or \"spectral\""), k("n_a", Integer, ""), k("n_b", Integer, ""), k("n_phi", Integer, "")];
const TOV: &[KeySpec] = &[k("k", Number, ""), k("gamma", Number, ""), k("rho_c", Number, ""), k("pressure_factor", Number, ""), k("radial_velocity", Number, "a·r/R inside the star")];
const STARS: &[KeySpec] = &[k("gamma", Number, ""), k("star", Tables, "k, rho_c, position, velocity")];
const XCTS: &[KeySpec] = &[k("puncture", Tables, "black holes: mass, position, momentum, spin"), k("star", Table, "k, gamma, rho_c"), k("omega", Vec3, ""), k("lapse_at_puncture", Number, ""), k("tolerance", Number, "")];
const LORENE: &[KeySpec] = &[k("file", Text, ""), k("star_centre", Tables, "")];

fn sections(r: &mut Registry) -> Result<(), String> {
    let s = |table, keys, systems, doc| SectionEntry { table, keys, systems, gpu: true, doc, build: None };
    r.section(s("grid", GRID, ALL, "the boxes"))?;
    r.section(s("initial_data", ID_TABLE, ALL, "the initial data (kind and its keys)"))?;
    r.section(s("gauge", GAUGE, ALL, "the gauge and the initial gauge"))?;
    r.section(s("evolution", EVOLUTION, ALL, "time, Courant factor, dissipation, the formulation and its damping"))?;
    r.section(s("device", DEVICE, ALL, "where the run is computed (not part of the checkpoint identity)"))?;
    r.section(s("checkpoint", CHECKPOINT, ALL, "what a completed run keeps of its checkpoints (not part of the checkpoint identity)"))?;
    r.section(s("fluid", FLUID, FLUIDS, "the fluid's numerics and equation of state"))?;
    Ok(r.section(s("observe", OBSERVE, ALL, "the observers ([[observe]])"))?)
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
    Ok(r.initial_data(d(
        "lorene",
        LORENE,
        FLUIDS,
        true,
        "a binary neutron star imported from LORENE",
    ))?)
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
        "magnetic" => "the magnetic field: E_mag, div B, max |B| ([fluid] mhd = true)",
        _ => "",
    };
    let systems = |kind: &str| match kind {
        "psi4" => VACUUM,
        "fluid" | "tracers" => FLUIDS,
        "magnetic" => &[FluidTree],
        "waves" | "track" => &[VacuumTree, FluidTree],
        _ => ALL,
    };
    for (kind, keys) in BUILTIN_OBSERVER_KEYS {
        r.observer(ObserverEntry { kind, keys, systems: systems(kind), requires: &[], doc: doc(kind), build: None })?;
    }
    Ok(())
}

/// The built-in observers' keys (those of [`crate::run::runfile::OBSERVER_KEYS`], with their documentation).
const BUILTIN_OBSERVER_KEYS: [(&str, &[KeySpec]); 10] = [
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
    ("magnetic", &[]),
];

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

const BOSON_STAR: &[KeySpec] = &[
    k("potential", Text, "\"mini\" (default), \"self-interacting\" (with lambda) or \"solitonic\" (with sigma0)"),
    k("lambda", Number, "λ of the self-interacting potential |φ|² + ½λ|φ|⁴"),
    k("sigma0", Number, "σ₀ of the solitonic potential |φ|²(1 − 2|φ|²/σ₀²)²"),
    k("superposition", Text, "two stars: \"adjusted\" (Helfer et al. 2021 eq. 45, default) or \"plain\""),
    k("dr", Number, "radial step of the equilibrium solve (default 1e-3)"),
    k("star", Tables, "central_amplitude, position, velocity, phase"),
];
const PROCA_STAR: &[KeySpec] = &[
    k("kappa", Number, "damping rate of the Gauss constraint (default 1)"),
    k("dr", Number, "radial step of the equilibrium solve (default 1e-3)"),
    k("star", Tables, "frequency or central_potential, position, velocity, phase"),
];

/// The fundamental fields: `kind = "boson_star"` (the complex scalar field of
/// [`crate::fields::complex_scalar`] on every box, [`crate::initial_data::boson_star::BosonStarSpec`]), `kind = "proca_star"` (the Proca
/// field of [`crate::fields::proca`], [`crate::fields::proca::star::ProcaStarSpec`]) and the observer `noether` of either. On refinement
/// boxes of vacuum spacetime, on the processor and the GPU (`numerical_relativity_gpu::builtin_gpu_matter` knows both
/// fields).
fn fields(r: &mut Registry) -> Result<(), String> {
    r.initial_data(InitialDataEntry {
        kind: "boson_star",
        keys: BOSON_STAR,
        systems: VACUUM,
        gpu: true,
        doc: "boson stars of a complex scalar field: solved, boosted and superposed",
        build: Some(|t| Ok(Box::new(crate::initial_data::boson_star::BosonStarSpec::from_table(t)?))),
    })?;
    r.initial_data(InitialDataEntry {
        kind: "proca_star",
        keys: PROCA_STAR,
        systems: VACUUM,
        gpu: true,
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
        let crate::run::SystemView::Tree(v) = cx.view else { return Err("noether observes refinement boxes".into()) };
        let r = &v.r;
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
        keys: crate::initial_data::fuka_hole::KEYS,
        systems: VACUUM,
        gpu: true,
        doc: "a single black hole imported from FUKA (evaluated by fuka-export), its inside filled smoothly",
        build: Some(|t| Ok(Box::new(crate::initial_data::fuka_hole::HoleSpec::from_table(t)?))),
    })?;
    Ok(r.initial_data(InitialDataEntry {
        kind: crate::initial_data::fuka::KIND,
        keys: crate::initial_data::fuka::KEYS,
        systems: FLUIDS,
        gpu: true,
        doc: "a binary neutron star imported from FUKA (evaluated by fuka-export), checked against the evolution's equation of state",
        build: Some(|t| Ok(Box::new(crate::initial_data::fuka::FukaImport::from_table(t)?))),
    })?)
}
