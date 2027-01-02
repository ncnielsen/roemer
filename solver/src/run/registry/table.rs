//! The table of the run file's keys: one row for each key of the program's own tables, initial data and observers, of every system. The
//! rows of the pieces with a module of their own stand there: cosmology, neutrinos, the worldtube observer and the data of FUKA.
//!
//! A row says the name, type and unit of a key, its default, what values it may have, when it counts, and what it is. Nothing else in
//! the program lists keys: the reader, its messages, the check for keys without effect and the guide's list come from here
//! ([`super::keys`]).

use super::keys::{need, need_beyond_default, KeySpec, Need, Preset, Version, When};
use super::KeyType::{self, *};
use crate::run::cards::MIN_BLOCK_POINTS;
use crate::run::machine::{CARD, COMPUTER, LINK};

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec::new(name, ty).doc(doc)
}

// ---- conditions that several keys share

const FROZEN_SPACETIME: Need = need(When::Off("evolution.cowling"), "has no effect with [evolution] cowling = true (the spacetime is not evolved): leave it out");
const NO_UNIVERSE: When = When::System(&["vacuum", "fluid", "complex_scalar", "proca"]);
const NOT_A_UNIVERSE: Need = need(NO_UNIVERSE, "has no effect in a cosmological run: leave it out");
const A_UNIVERSE: &[Need] = &[need(When::System(&["cosmology"]), "belongs to system = \"cosmology\"")];
const ON_A_GPU: &[Need] = &[need_beyond_default(When::Is("device.kind", &["gpu"]), "needs kind = \"gpu\"")];
const ON_A_GPU_EVEN_DEFAULT: &[Need] = &[need(When::Is("device.kind", &["gpu"]), "needs kind = \"gpu\"")];
const FIELD_SHAPE: &[Need] = &[need(When::Given(&[".a_b", ".b_max", ".e_mag"]), "has no effect without an initial field (it is that field's shape): give a_b, b_max or e_mag, or leave it out")];
const GAS_LAW: &[Need] = &[need(When::Is("fluid.eos.kind", &["gamma_law"]), "is K of a star of p = K ρ^Γ: leave it out with this [fluid.eos] kind, which gives the pressure itself")];
const A_PROFILE: &[Need] = &[need(When::Given(&["fluid.atmosphere.profile"]), "bounds or extends the radial profile: it needs profile = { r0 = …, power = … }")];
const SPECTRAL: &[Need] = &[need(When::SpectralSolve, "applies to solver = \"spectral\" only")];
const DAMPED: &[Need] = &[need(When::Not("evolution.formulation", &["bssn"]), "is for the Z4 formulations: BSSN (formulation = \"bssn\") has no constraint damping")];
const OWN_LAPSE: Need = need(When::StartIsChosen, "has no effect with this kind of initial data: the run starts with their lapse and shift; leave it out");
const COMMON: &[Need] = &[need(When::Is(".body", &["common"]), "has no effect here: it belongs to the search for the common horizon of two or more black holes (body = \"common\")")];
const COLLAPSE: &[Need] = &[need(When::FluidOnBoxes, "has no effect here: it belongs to the search in a star on refined levels")];

// ---- the main reader's tables

pub(crate) const GRID: &[KeySpec] = &[
    k("spacing", Number, "spacing of the coarsest level").required().above(0.0).unit("L"),
    k("points", Integer, "points per side of a box; 4k + 1 with refined levels").required().from(9.0),
    k("levels", Integer, "nested boxes, the spacing halved from each to the next").or_whole(1).from(1.0),
    k("centre", Vec3, "centre of the boxes").or_zeros().unit("L").idle(&[
        need_beyond_default(When::NotPointStar, "has no effect for a star on one level (its grid is centred on the star): leave it out, or use levels ≥ 2"),
        need_beyond_default(NO_UNIVERSE, "has no effect in a cosmological run (its box goes from 0 on along each axis): leave it out"),
    ]),
    k("follow", Table, "the refined boxes, one per level, follow a body").keys(FOLLOW),
    k("chains", Table, "one box per body on the finer levels, each following it (Proca stars: the boxes stay where they are built)").keys(CHAINS),
    k("adaptive", Table, "adaptive refinement: the boxes of the finer levels are laid out anew from a criterion").keys(ADAPTIVE),
];
const FOLLOW: &[KeySpec] = &[
    k("body", Integer, "the puncture or star that is followed, counted from 1 in the order of the file; or the mean of all").required().from(1.0).words(&["mean"]),
    k("first_level", Integer, "the first level that moves").or_whole(2).from(2.0),
];
const CHAINS: &[KeySpec] = &[
    k("first_level", Integer, "from this level on one box per body").required().from(2.0),
    k("points", Integer, "points per side of those boxes").or_computed("[grid] points").from(9.0).four_k(),
    k("common_points", Integer, "points per side of the last single box, on the level before first_level")
        .or_computed("[grid] points")
        .from(9.0)
        .four_k()
        .needs(&[need(When::Above(".first_level", 2.0), "needs first_level ≥ 3 (the last single box is level first_level − 1; level 1 has [grid] points)")]),
];
const ADAPTIVE: &[KeySpec] = &[
    k("every_steps", Integer, "steps of level 1 between two regrids").or_whole(4).from(1.0),
    k("criterion", Text, "what tags a point").or_word("chi_gradient").words(&["chi_gradient", "lapse_gradient", "chi_second", "lapse_second", "none"]),
    k("threshold", Number, "a point whose undivided difference exceeds this needs the next finer level")
        .or(0.02)
        .above(0.0)
        .idle(&[need(When::Not("grid.adaptive.criterion", &["none"]), "has no effect with criterion = \"none\": leave it out")]),
    k("first_level", Integer, "the coarsest level rebuilt").or_computed("that of [grid.chains], else 2").from(2.0),
    k("buffer", Integer, "parent cells added around every cluster of tagged points").or_whole(2),
    k("min_box", Integer, "fewest points per side of a box").or_whole(9).from(9.0).four_k(),
    k("max_box", Integer, "most points per side of a cluster before it is cut (0: no limit)").or_whole(0),
    k("max_boxes", Integer, "most boxes per level").or_whole(8).from(1.0),
    k("efficiency", Number, "least fraction of tagged points in a box").or(0.7).above(0.0).to(1.0),
    k("puncture_points", Integer, "each puncture also tags a box of this many points").or_computed("[grid.chains] points, else 0").from(9.0).four_k().or_zero(),
];

/// The conditions at the outer edge ("sommerfeld" and "fixed" also of the other formulations, in rows of their own).
pub(crate) const BOUNDARY: &[KeySpec] = &[
    k(
        "kind",
        Text,
        "the outer edge: outgoing waves with the interior's own rate of change, or alone; repeating after points × spacing; or, for a universe, its outer three layers homogeneous",
    )
    .or_word("interior_rate")
    .words(&["interior_rate", "sommerfeld", "periodic", "flrw"])
    .must(When::System(&["cosmology"]))
    .idle(&[FROZEN_SPACETIME]),
    k("fall_off", Number, "the interior's rate of change is taken times (r_i/r) to this power, r_i being the distance of the nearest point inside from the centre; 3 is exact for a field at rest that falls off as 1/r²")
        .or(1.0)
        .from(0.0)
        .to(10.0)
        .needs(&[need(When::Is("boundary.kind", &["interior_rate"]), "acts with kind = \"interior_rate\" only: leave it out")])
        .idle(&[FROZEN_SPACETIME]),
];

pub(crate) const GAUGE: &[KeySpec] = &[
    k("lapse", Text, "the slicing condition").or_word("1+log").words(&["1+log", "harmonic", "frozen"]).idle(&[FROZEN_SPACETIME, NOT_A_UNIVERSE]),
    k("shift", Text, "the shift condition").or_word("gamma_driver").words(&["gamma_driver", "harmonic", "frozen"]).idle(&[FROZEN_SPACETIME, NOT_A_UNIVERSE]),
    k("eta", Number, "damping of the Gamma driver; 1 to 2 over the mass is usual").required().unit("1/L").idle(&[
        need(When::Is("gauge.shift", &["gamma_driver"]), "has no effect with this shift (it damps the Gamma driver, shift = \"gamma_driver\"): leave it out"),
        FROZEN_SPACETIME,
        NOT_A_UNIVERSE,
    ]),
    k("initial", Text, "the lapse at the start, with zero shift; or the data's own lapse and shift (xcts, lorene, fuka, fuka_hole)")
        .or_computed("`\"from_data\"` for data that have a lapse and shift, `\"pre_collapsed\"` for punctures, else `\"one\"`")
        .before(&[(Version(0, 17), Preset::Computed("`\"from_data\"` for data that have a lapse and shift, else `\"one\"`"))], When::Is("initial_data.kind", &["punctures"]))
        .words(&["one", "pre_collapsed", "from_data"])
        .idle(&[OWN_LAPSE]),
    k("mu_l", Number, "μ_L of the lapse ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref)").or(4.0).from(0.0).needs(A_UNIVERSE),
];

const T_END: KeySpec = k("t_end", Number, "the run ends here").required().above(0.0).unit("L").why("the run must end at a positive time");
const COURANT: KeySpec = k("courant", Number, "time step / spacing, both of the coarsest level").or(0.25).above(0.0);
const DISSIPATION: KeySpec = k("dissipation", Number, "the Kreiss–Oliger factor of the dissipation").from(0.0).why("below 0 it amplifies the shortest waves; 0.1 to 0.5 is usual");

const SEVERAL_LEVELS: Need = need(When::Above("grid.levels", 1.0), "has no effect with one level (nothing is joined): leave it out, or use [grid] levels ≥ 2");

pub(crate) const EVOLUTION: &[KeySpec] = &[
    T_END,
    COURANT.to(0.5),
    DISSIPATION.or(0.1).to(1.0).idle(&[FROZEN_SPACETIME]),
    k("dissipation_shift_weight", Number, "adds this times |βⁱ| to the dissipation along xⁱ (0: off)")
        .or(0.0)
        .from(0.0)
        .to(10.0)
        .why("8/3, written 2.6666666666666665, is the value for fourth-order operators")
        .idle(&[FROZEN_SPACETIME]),
    k("cowling", Bool, "stars: the spacetime stays fixed, only the fluid evolves")
        .or_flag(false)
        .needs(&[need_beyond_default(When::System(&["fluid"]), "applies to system = \"fluid\" only")]),
    k("formulation", Text, "the form of Einstein's equations").or_word("z4c").words(&["z4c", "ccz4", "z4cc", "bssn"]).idle(&[FROZEN_SPACETIME]),
    k("damping", Table, "the damping of the constraints; positive values damp").keys(DAMPING).always().idle(&[FROZEN_SPACETIME]),
    k("impose_algebraic_constraints", Bool, "det γ̃ = 1 and tr Ã = 0 after every step").or_flag(false).idle(&[FROZEN_SPACETIME]),
    k("ricci_gamma", Text, "which Γ stands without a derivative in the conformal Ricci tensor (\"from_metric\": as published)")
        .or_word("evolved")
        .words(&["evolved", "from_metric"])
        .needs(&[need(When::Is("evolution.formulation", &["z4c"]), "is a choice of formulation = \"z4c\" only: leave it out")])
        .idle(&[FROZEN_SPACETIME]),
    k("dissipation_weight", Text, "\"sqrt_chi\": the dissipation times √χ at each point").or_word("one").words(&["one", "sqrt_chi"]).idle(&[
        need_beyond_default(
            When::Any(&[When::NotZero("evolution.dissipation"), When::NotZero("evolution.dissipation_shift_weight")]),
            "has no effect with dissipation = 0 (there is no dissipation to weight): leave it out, or give a dissipation",
        ),
        FROZEN_SPACETIME,
    ]),
    k("join_order", Integer, "runs without a fluid: points per axis of the interpolation by which a finer box takes its edge from its parent, 4 or 6")
        .or_whole(4)
        .from(4.0)
        .to(6.0)
        .idle(&[SEVERAL_LEVELS]),
    k("join_uncopied", Integer, "runs without a fluid: layers of the coarser points inside the edge of a finer box that keep their own values when the others take the finer box's")
        .or_whole(1)
        .from(0.0)
        .to(8.0)
        .idle(&[SEVERAL_LEVELS]),
    k("join_refill", Bool, "runs without a fluid: a finer box takes its edge once more when its parent has taken the values of its boxes; acts with join_uncopied = 0, with join_order = 6 up to 1")
        .or_flag(false)
        .idle(&[SEVERAL_LEVELS]),
    k("hubble_courant", Number, "C_H of Δτ = min(C_CFL Δx, C_H/ℋ_ref)").or(0.01).above(0.0).needs(A_UNIVERSE),
];
const DAMPING: &[KeySpec] = &[
    k("kappa1", Number, "κ₁ of the constraint damping; 0.02 over the mass is usual").required().from(0.0).why("it damps the constraints").unit("1/L").needs(DAMPED),
    k("kappa2", Number, "κ₂ of the constraint damping").or(0.0).needs(DAMPED),
    k("divide_by_lapse", Bool, "κ₁/α in the place of κ₁").or_flag(false).needs(DAMPED).idle(&[need_beyond_default(
        When::NotZero("evolution.damping.kappa1"),
        "has no effect with kappa1 = 0 (there is no damping to divide): leave it out, or give a kappa1",
    )]),
    k("kappa3", Number, "κ₃ of CCZ4: how much of Z there is in the terms with the shift's derivatives; 1 is the covariant system, 0.5 the usual choice with a black hole")
        .or(1.0)
        .from(0.0)
        .to(1.0)
        .needs(&[need_beyond_default(When::Is("evolution.formulation", &["ccz4"]), "belongs to formulation = \"ccz4\": leave it out")]),
    GAUSS.needs(&[need(When::System(&["proca"]), "belongs to system = \"proca\"")]),
];
const GAUSS: KeySpec = k("gauss", Number, "damping rate of the Proca field's Gauss constraint").or(1.0).from(0.0);
/// The damping that the builder of Proca stars takes with their table.
pub(crate) const PROCA_DAMPING: &[KeySpec] = &[GAUSS];

pub(crate) const DEVICE: &[KeySpec] = &[
    DEVICE_KIND,
    k("ram_expansion", Bool, "what does not fit the card waits in main memory: the coarse boxes of a refinement tree, or a universe's box")
        .or_flag(false)
        .needs(ON_A_GPU),
    k("memory_budget_gb", Number, "the card's memory to plan the run for, in place of its free memory less 1 GB")
        .above(0.0)
        .unit("GB")
        .needs(&[need(When::On("device.ram_expansion"), "needs ram_expansion = true")]),
    GPUS,
    BLOCK_POINTS,
    COMPUTERS,
    MACHINE,
    MACHINE_FILE,
];
const DEVICE_KIND: KeySpec = k("kind", Text, "where the run is computed").or_word("cpu").words(&["cpu", "gpu"]);
const GPUS: KeySpec = k("gpus", IntegerOrIntegers, "how many cards, \"all\" of them, or a list of their numbers").or_whole(1).needs(ON_A_GPU_EVEN_DEFAULT);
const BLOCK_POINTS: KeySpec =
    k("block_points", Integer, "about how many points per side a block of a box has on several cards").or_computed("chosen for the cards").from(MIN_BLOCK_POINTS as f64).needs(ON_A_GPU_EVEN_DEFAULT);
const COMPUTERS: KeySpec =
    k("computers", Texts, "black holes, boson and Proca stars, light and other fields, stars on refinement trees and cosmological runs: another computer whose cards take part, as [\"192.168.1.2:4040\"], where `roemer assist` listens").needs(ON_A_GPU_EVEN_DEFAULT);
const MACHINE: KeySpec = k("machine", Table, "numbers of the cards and connections given in place of measured ones").keys(MACHINE_TABLES).needs(ON_A_GPU_EVEN_DEFAULT);
const MACHINE_FILE: KeySpec = k("machine_file", File, "... or a file with those tables")
    .needs(&[need(When::Is("device.kind", &["gpu"]), "needs kind = \"gpu\""), need(When::Absent("device.machine"), "and the table [device.machine] both give the cards' numbers: leave one out")]);

/// The tables of `[device.machine]`, also of a `machine_file`.
pub(crate) const MACHINE_TABLES: &[KeySpec] = &[
    k("computer", Tables, "the computers: first the one with the run").keys(&[
        k(COMPUTER[0], Number, "free memory of the processor").above(0.0).unit("GB"),
        k(COMPUTER[1], Number, "cores of the processor (reported only)").above(0.0),
        k(COMPUTER[2], Number, "threads of the processor (reported only)").above(0.0),
    ]),
    k("card", Tables, "the cards in their order, first those of the computer with the run").keys(&[
        k("computer", Integer, "0: of the computer with the run, 1: of the other one").or_whole(0).to(1.0),
        k("name", Text, "the card's name"),
        k("scatter", Number, "how far the timings scattered").above(0.0),
        k(CARD[0], Number, "what the run may take of the card's memory").above(0.0).unit("GB"),
        k(CARD[1], Number, "for every launch of a stage, beyond the time of its points").from(0.0).unit("µs"),
        k(CARD[2], Number, "per point and stage").above(0.0).unit("ns"),
        k(CARD[3], Number, "per point of a border packed and unpacked").above(0.0).unit("ns"),
        k(CARD[4], Number, "per point of a box's outer band filled from its parent").above(0.0).unit("ns"),
        k(CARD[5], Number, "more per point and stage at the outer boundary").from(0.0).unit("ns"),
    ]),
    k("link", Tables, "the connections").keys(&[
        k("between", Any, "two cards such as [0, 1], \"cards\" (any two of one computer) or \"computers\"").required(),
        k("scatter", Number, "how far the timings scattered").above(0.0),
        k(LINK[0], Number, "the delay of a copy").from(0.0).unit("µs"),
        k(LINK[1], Number, "the speed, each way").above(0.0).unit("GB/s"),
    ]),
    k("fields", Integer, "fields per point for which the times were measured").or_whole(crate::spacetime::z4c::Z4C_FIELDS).from(crate::spacetime::z4c::Z4C_FIELDS as f64),
];

pub(crate) const CHECKPOINT: &[KeySpec] = &[
    k("keep_last", Bool, "a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (`roemer run --from`); not for a universe").or_flag(false),
    k("minutes", Number, "the time between two checkpoints").or(15.0).above(0.0).unit("min"),
];

pub(crate) const FLUID: &[KeySpec] = &[
    k("eos", Table, "the equation of state").required().keys(EOS),
    k("reconstruction", Text, "reconstruction at the cell faces").or_word("mc").words(&["mc", "wenoz", "ppm", "mp5"]),
    k("riemann", Text, "the Riemann solver (with a magnetic field \"hlle\" only)").or_word("hlle").words(&["hlle", "hllc"]),
    k("positivity", Bool, "the positivity-preserving flux limiter of the rest-mass density").or_flag(false),
    k("prolongation", Text, "refined grids: how a box's ghost cells come from its parent")
        .or_word("mc")
        .words(&["mc", "minmod"])
        .idle(&[need(When::NotPointStar, "has no effect for a star on one level (nothing is prolonged): leave it out, or use [grid] levels ≥ 2")]),
    k("coupling", Text, "how the metric comes from the grid's points to the cells and their faces, and the stress-energy back; without this key by the mean of the nearest neighbours")
        .words(&["fourth_order"])
        .idle(&[need(When::NotPointStar, "has no effect for a star on one level (its cells are the grid's points): leave it out, or use [grid] levels ≥ 2")]),
    k("excision_lapse", Number, "inside an apparent horizon the fluid is held at the atmosphere where the lapse is below this (0: off)").or(crate::hydro::fluid3d::DEFAULT_EXCISION_LAPSE).from(0.0).below(1.0),
    k("atmosphere", Table, "how the atmosphere is held").keys(ATMOSPHERE).always(),
    k("magnetic", Table, "the magnetic field (ideal GRMHD); without this table there is none").keys(MAGNETIC),
];
pub(crate) const MAGNETIC: &[KeySpec] = &[
    k("a_b", Number, "the initial field by its amplitude A_b"),
    k("b_max", Number, "... or by its largest |B|").from(0.0).unit("1/L"),
    k("e_mag", Number, "... or by its energy").from(0.0).unit("L"),
    k("p_cut", Number, "P_cut of the initial field / the star's central pressure").or(0.04).from(0.0).below(1.0).idle(FIELD_SHAPE),
    k("n_s", Number, "the exponent of A_φ ∝ max(P − P_cut, 0)^n_s").or(2.0).from(1.0).idle(FIELD_SHAPE),
    k("xi", Number, "damping of the generalised Lorenz gauge").or_computed("1.5 / the coarsest time step").from(0.0).unit("1/L"),
    k("w_max", Number, "cap of the Lorentz factor after the recovery (0: none)").or(10.0).above(1.0).or_zero(),
    k("p_limits", Bool, "the limits of the pressure after the recovery").or_flag(true),
    k("outer_boundary", Text, "the vector potential in the outermost ghost cells").or_word("extrapolate").words(&["extrapolate", "gradient", "fixed"]),
];
const OWN_PIECES: &[Need] = &[need(When::Absent(".name"), "and name both give the pieces: leave one out")];
pub(crate) const EOS: &[KeySpec] = &[
    k("kind", Text, "a gas p = (Γ − 1) ρ ε; a piecewise polytrope with a thermal part; a table; or that of the initial data (lorene)")
        .required()
        .words(&["gamma_law", "piecewise", "tabulated", "from_data"]),
    k("gamma", Number, "Γ of the gas").required().above(1.0).only("kind", &["gamma_law"]),
    k("name", Text, "a piecewise polytrope that the program knows (Read et al. 2009)")
        .words(&["sly", "apr4", "fps", "wff1", "eng", "mpa1", "ms1", "ms1b", "h4", "alf2", "gamma2"])
        .only("kind", &["piecewise"]),
    k("k0", Number, "K of the first piece").only("kind", &["piecewise"]).needs(OWN_PIECES).must(When::Absent(".name")),
    k("gammas", Numbers, "Γ of each piece").only("kind", &["piecewise"]).needs(OWN_PIECES).must(When::Absent(".name")),
    k("densities", Numbers, "the densities between the pieces").unit("L⁻²").only("kind", &["piecewise"]).needs(OWN_PIECES),
    k("gamma_th", Number, "Γ of the thermal part").or(1.75).above(1.0).below(3.0).only("kind", &["piecewise"]),
    k("table", File, "a stellarcollapse.org table (HDF5)").required().only("kind", &["tabulated"]),
    k("cold_temperature_mev", Number, "the stars' temperature").or(0.01).above(0.0).unit("MeV").only("kind", &["tabulated"]),
    k("atm_temperature_mev", Number, "the atmosphere's temperature").or(0.01).above(0.0).unit("MeV").only("kind", &["tabulated"]),
    k("atm_ye", Number, "the atmosphere's electron fraction").or_computed("β-equilibrium at its density").only("kind", &["tabulated"]),
];
pub(crate) const ATMOSPHERE: &[KeySpec] = &[
    k("rho_atm", Number, "the atmosphere's density, of every star").required().above(0.0).unit("L⁻²"),
    k("threshold", Number, "a cell with D at or below this × rho_atm is reset").or(100.0).from(1.0),
    k("reset_below", Number, "failed recoveries below this density become atmosphere").or_computed("1e4 rho_atm").above(0.0).unit("L⁻²"),
    k("cold_below", Number, "failed recoveries below this density take the cold recovery").or_computed("1e6 rho_atm").above(0.0).unit("L⁻²"),
    k("pressure_floor", Number, "the lowest pressure of the recovery").or(1e-16).above(0.0).unit("L⁻²"),
    k("profile", Table, "a floor that falls off as (r0/r)^power beyond r0").keys(&[
        k("r0", Number, "where the fall begins").required().above(0.0).unit("L"),
        k("power", Number, "its power").required().from(0.0),
    ]),
    k("failed_recovery", Text, "what a failed recovery below reset_below keeps").or_computed("\"atmosphere\" with a magnetic field, else \"keep_density\"").words(&["keep_density", "atmosphere"]),
    k("rho_floor", Number, "the profile never falls below this density, or the table's lowest").above(0.0).words(&["table"]).unit("L⁻²").needs(A_PROFILE),
    k("temperature_power", Number, "with a table: the atmosphere's temperature falls as (r0/r)^this beyond r0").above(0.0).needs(A_PROFILE),
];

pub(crate) const ID_TABLE: &[KeySpec] = &[k("kind", Text, "what the run starts from").required()];
pub(crate) const OBSERVE: &[KeySpec] = &[
    k("kind", Text, "what is measured").required(),
    k("name", Text, "the name of its series in the output; needed with two observers of one kind").or_computed("the kind"),
    EVERY.required(),
];
const EVERY: KeySpec = k("every", Number, "the time between two outputs").above(0.0).unit("L").why("the time between outputs must be positive");

// ---- initial data

const POSITION: KeySpec = k("position", Vec3, "its place at the start").required().unit("L");
const VELOCITY: KeySpec = k("velocity", Vec3, "its velocity, below 0.9 of light's").or_zeros().unit("c");
const PHASE: KeySpec = k("phase", Number, "the phase of the field at the start").or(0.0);
const POLYTROPE_K: KeySpec = k("k", Number, "K of the star's p = K ρ^Γ at the start").required().above(0.0).needs(GAS_LAW);
const RHO_C: KeySpec = k("rho_c", Number, "the central rest-mass density").required().above(0.0).unit("L⁻²");

const PUNCTURE: &[KeySpec] = &[
    k("bare_mass", Number, "the bare mass").required().above(0.0).unit("L"),
    POSITION,
    k("momentum", Vec3, "the Bowen–York momentum").or_zeros().unit("L"),
    k("spin", Vec3, "the Bowen–York spin, an angular momentum").or_zeros().unit("L²"),
];
pub(crate) const PUNCTURES: &[KeySpec] = &[
    k("puncture", Tables, "the black holes, one table each").required().keys(PUNCTURE),
    k("solver", Text, "how the constraint of holes with momentum or spin is solved").or_computed("\"spectral\" for one or two such holes, else \"finite_difference\"").words(&["finite_difference", "spectral"]),
    k("n_a", Integer, "spectral: collocation points in A").or_whole(40).from(4.0).to(64.0).needs(SPECTRAL),
    k("n_b", Integer, "spectral: collocation points in B").or_whole(40).from(4.0).to(64.0).needs(SPECTRAL),
    k("n_phi", Integer, "spectral: collocation points in φ").or_whole(16).from(1.0).to(64.0).needs(SPECTRAL),
];
pub(crate) const TOV: &[KeySpec] = &[
    POLYTROPE_K,
    RHO_C,
    k("pressure_factor", Number, "the initial pressure times this").or(1.0).above(0.5).below(1.5),
    k("radial_velocity", Number, "a radial velocity a·r/R inside the star, a at its surface").or(0.0).above(-0.5).below(0.5).unit("c"),
];
pub(crate) const STARS: &[KeySpec] = &[k("star", Tables, "the stars, one table each").required().keys(&[POLYTROPE_K, RHO_C, POSITION, VELOCITY])];
pub(crate) const XCTS: &[KeySpec] = &[
    k("puncture", Tables, "black holes, one table each").keys(PUNCTURE),
    k("star", Tables, "or one star at the centre").keys(&[POLYTROPE_K, RHO_C]),
    k("omega", Vec3, "angular velocity of the frame: the shift becomes Ω × r far away").or_zeros().unit("1/L"),
    k("lapse_at_puncture", Number, "the lapse at the punctures").or(0.0).from(0.0).to(1.0).idle(&[
        need(When::Absent("initial_data.star"), "has no effect with a star (it is the black holes' punctures' lapse): leave it out"),
        need(When::Not("gauge.initial", &["one", "pre_collapsed"]), "has no effect without the solve's own lapse ([gauge] initial = \"from_data\", the default of this kind): leave one of the two out"),
    ]),
    k("tolerance", Number, "Newton's method ends when the largest update is below this").or(1e-10).above(0.0).below(1e-3),
];
/// The stars' centres of imported data (`star_centre`).
pub(crate) const STAR_CENTRE: &[KeySpec] = &[k("position", Vec3, "the centre of a star").required().unit("L")];
pub(crate) const LORENE: &[KeySpec] = &[
    k("file", File, "the values of lorene-export").required(),
    k("star_centre", Tables, "the two stars' centres, for boxes that follow them").keys(STAR_CENTRE),
];
/// `kind = "fuka"`: LORENE's and the tolerance of the comparison of the equations of state. (The kept table has beside them the evolution's `eos`, the
/// table `[fluid.eos]`, and `rho_atm`.)
pub(crate) const FUKA: &[KeySpec] = &[
    k("file", File, "the values of fuka-export (at the points of roemer fuka-points)").required(),
    k("star_centre", Tables, "the two stars' centres, as fuka-export --centres prints them").keys(STAR_CENTRE),
    k("eos_tolerance", Number, "the largest relative difference of FUKA's pressure from the evolution's").or(0.01).above(0.0).below(1.0),
];
/// `kind = "fuka_hole"`.
pub(crate) const FUKA_HOLE: &[KeySpec] = &[
    k("file", File, "the values of fuka-export (at the points of roemer fuka-points)").required(),
    k("horizon_radius", Number, "the coordinate radius of FUKA's excision sphere, the apparent horizon").required().above(0.0).unit("L"),
    k("mass", Number, "the Christodoulou mass the file must have").or_computed("not checked").above(0.0).unit("L"),
    k("dimensionless_spin", Number, "the dimensionless spin the file must have").or_computed("not checked").above(-1.0).below(1.0),
    k("filling_order", Integer, "derivatives of the filling inside that are the data's at the horizon").or_whole(crate::initial_data::fuka_hole::FILLING_ORDER).from(2.0).to(7.0),
];
/// `[complex_scalar]`: the field's equation.
pub(crate) const COMPLEX_SCALAR: &[KeySpec] = &[
    k("potential", Text, "V(|φ|²): |φ|², with ½λ|φ|⁴ added, or |φ|²(1 − 2|φ|²/σ₀²)²").or_word("mini").words(&["mini", "self_interacting", "solitonic"]),
    k("lambda", Number, "λ of the self-interacting potential").required().only("potential", &["self_interacting"]),
    k("sigma0", Number, "σ₀ of the solitonic potential").required().above(0.0).only("potential", &["solitonic"]),
];
pub(crate) const BOSON_STAR: &[KeySpec] = &[
    k("superposition", Text, "how two stars are put together (\"adjusted\": Helfer et al. 2021, eq. 45)").or_computed("\"adjusted\" for two stars, else \"plain\"").words(&["adjusted", "plain"]),
    DR,
    k("star", Tables, "the stars, one table each").required().keys(&[k("central_amplitude", Number, "A(0) of φ = A(r) e^{i(ωt + phase)}").required().above(0.0), POSITION, VELOCITY, PHASE]),
];
pub(crate) const PROCA_STAR: &[KeySpec] = &[
    DR,
    k("star", Tables, "the stars, one table each").required().keys(&[
        k("frequency", Number, "ω, on the branch from the Newtonian limit").above(0.8).below(1.0).why("fundamental Proca stars have 0.81 < ω < 1 (Brito et al. 2016); 0.814 to 0.983 is found"),
        k("central_potential", Number, "... or |Φ| at the centre").above(0.0),
        POSITION,
        VELOCITY,
        PHASE,
    ]),
];
const DR: KeySpec = k("dr", Number, "radial step of the equilibrium solve").or(1e-3).above(0.0).to(0.05);

// ---- observers

const LEVEL: KeySpec = k("level", Integer, "the level that is read (1: the coarsest)").or_computed("the finest");
const RADIUS: KeySpec = k("radius", Number, "radius of the sphere").unit("L");
const RINGS: KeySpec = k("n_theta", Integer, "rings of the sphere, 2 n_theta points on each");

pub(crate) const CONSTRAINTS: &[KeySpec] =
    &[LEVEL.idle(A_SHELL), k("r_in", Number, "inner radius of the shell").or(0.0).unit("L").idle(A_SHELL), k("r_out", Number, "its outer radius").or_computed("0.8 × the level's half-width").unit("L").endless().idle(A_SHELL)];
const A_SHELL: &[Need] = &[need(NO_UNIVERSE, "has no effect in a cosmological run (the constraints are those of the whole periodic box): leave it out")];
pub(crate) const ADM: &[KeySpec] = &[RADIUS.or_computed("0.8 × the coarsest half-width, at most 4 cells from its face"), RINGS.or_computed("48")];
pub(crate) const PSI4: &[KeySpec] = &[RADIUS.or_computed("0.8 × the coarsest half-width, at most 6 cells from its face"), RINGS.or_computed("48")];
pub(crate) const WAVES: &[KeySpec] = &[
    k("radii", Numbers, "radii of the spheres").or_computed("one, as psi4's radius").unit("L"),
    k("l_max", Integer, "the highest l of the modes").or_whole(4),
    RINGS.or_computed("48, or 2 l_max + 4 if that is more"),
];
pub(crate) const HORIZON: &[KeySpec] = &[
    LEVEL,
    k("body", Integer, "the black hole about which it is searched, as it moves, counted from 1; or \"common\", the surface round all of them")
        .or_computed("about the centre")
        .words(&["common"])
        .must(When::SeveralHoles),
    k("r0", Number, "the first search starts at 1.3 × this radius").required().unit("L"),
    k("l_max", Integer, "the highest l of the surface").or_computed("6; in runs of a fluid 4"),
    k("max_separation", Number, "a common horizon is searched once the holes are closer than this").or_computed("3 × their total mass").unit("L").endless().idle(COMMON),
    k("retry_shrink", Number, "a failed search for it is repeated once the separation has fallen by this factor").idle(COMMON),
    k("centre", Vec3, "where the first search is centred").or_computed("[grid] centre").unit("L").idle(COLLAPSE),
    k("fast_below_lapse", Number, "with the lapse at the centre below this the searches come every fast_every (0: off)").or(0.3).idle(COLLAPSE),
    k("fast_every", Number, "... at least one coarse step").or_computed("every / 4").unit("L").idle(COLLAPSE),
];
pub(crate) const FIELDS: &[KeySpec] = &[
    k("fields", Texts, "the fields written").or_computed("alpha, chi, K, H, and with a fluid rho; phi and alpha in scalar–Gauss–Bonnet runs"),
    k("levels", AllOrIntegers, "the levels written").or_word("all"),
    k("stride", Integer, "every so many points").or_whole(1).from(1.0),
    k("precision", Text, "of the numbers in the file").or_word("double").words(&["double", "single"]),
    k("plane", Text, "only the points on this plane").or_computed("the volume").words(&["xy", "xz", "yz"]),
    k("plane_at", Number, "where the plane crosses the third axis").or_computed("the grid's centre").unit("L").needs(&[need(When::Given(&[".plane"]), "needs plane")]),
];
pub(crate) const TRACERS: &[KeySpec] = &[
    k("count", Integer, "how many tracers, placed by rest mass").from(1.0),
    k("points", Integers3, "... or on a lattice: its points along each axis").from(1.0),
    k("positions", Vec3s, "... or where you say").unit("L"),
    k("rho_min", Number, "only where the density is above this").or_computed("100 rho_atm by rest mass, none on a lattice").unit("L⁻²").idle(&[need(When::Placed(&["count", "points"]), PLACED)]),
    k("box_min", Vec3, "a corner of the lattice").unit("L").must(When::Placed(&["points"])).idle(&[need(When::Placed(&["points"]), PLACED)]),
    k("box_max", Vec3, "the opposite corner").unit("L").must(When::Placed(&["points"])).idle(&[need(When::Placed(&["points"]), PLACED)]),
    k("integrate_every_steps", Integer, "steps of level 1 between two moves of the tracers").or_whole(1).from(1.0),
    k("unbound", Text, "when a tracer counts as unbound: −h u_t > 1 or −u_t > 1").or_word("bernoulli").words(&["bernoulli", "geodesic"]),
];
const PLACED: &str = "has no effect with this placement of the tracers (count takes rho_min; points box_min, box_max and rho_min; positions nothing more)";

// ---- the generalized harmonic system ([evolution] formulation = "gh")

/// The largest `points` and `levels` of these two systems (more fit no computer, and spacings below 2⁻⁵⁹ no `f64` coordinate).
const POINTS_MAX: f64 = 100_000.0;
const LEVELS_MAX: f64 = 60.0;
/// Their largest `courant`: a gauge wave ran 600 steps with 0.75 and stopped with values that are not finite after 28 steps with 0.8
/// (dissipation 0.1; the usual value is 0.25).
const COURANT_MAX: f64 = 0.75;

const HOLE_POINTS: KeySpec = k("points", Integer, "points per side of every box; 4k + 1 with refined levels").required().to(POINTS_MAX);
const HOLE_LEVELS: KeySpec = k("levels", Integer, "nested boxes, the spacing halved from each to the next").or_whole(1).from(1.0).to(LEVELS_MAX);
const HOLE_MASS: KeySpec = k("mass", Number, "the mass").required().above(0.0).unit("L");
const KERR_A: KeySpec = k("kerr_a", Number, "the spin's length a = J/M, along z; below the mass").or(0.0).unit("L");
const ONE_CARD: &[KeySpec] = &[DEVICE_KIND, GPUS, BLOCK_POINTS, COMPUTERS, MACHINE, MACHINE_FILE];
/// The excised hole.
const EXCISED: KeySpec = k("body", Integer, "the black hole, counted from 1").required().from(1.0).to(1.0).why("one black hole can be excised");
const SHIFT_TERM: KeySpec = k("shift_term", Bool, "a term against the growth of the shortest waves inside the horizon");

pub(crate) mod gh {
    use super::*;
    /// The initial data with a black hole.
    const HOLES: &[&str] = &["kerr_schild", "harmonic_schwarzschild"];
    pub const GRID: &[KeySpec] = &[
        super::GRID[0],
        HOLE_POINTS.from((2 * crate::spacetime::gh::grid::BAND + 5) as f64),
        HOLE_LEVELS,
        k("centre", Vec3, "centre of the boxes").or_zeros().unit("L"),
        k("follow", Table, "the refined boxes follow the black hole")
            .keys(&[k("body", Integer, "the black hole, counted from 1").required().from(1.0).to(1.0).why("there is one black hole")])
            .idle(&[need(When::Above("grid.levels", 1.0), FOLLOW), need(When::Is("initial_data.kind", HOLES), FOLLOW)]),
    ];
    const FOLLOW: &str = "has no effect here: the boxes from level 2 on follow a black hole (levels ≥ 2 and kind = \"kerr_schild\" or \"harmonic_schwarzschild\")";
    pub const BOUNDARY: &[KeySpec] = &[k("kind", Text, "the outer edge: outgoing waves, its first values kept, or the constraints held at zero there (on the processor; it needs constraint damping, a small shift at the edge and shorter steps)")
        .or_computed("`\"fixed\"` for a black hole at rest, else `\"sommerfeld\"`")
        .words(&["sommerfeld", "fixed", "constraint_preserving"])];
    pub const GAUGE: &[KeySpec] = &[
        k("source", Text, "H_a: that of the data, kept, or zero").or_word("initial").words(&["initial", "harmonic"]),
        k("mu_l", Number, "μ_L of the damped-wave gauge (Lindblom & Szilágyi 2009)").or(0.0).unit("1/L"),
        k("mu_s", Number, "μ_S of the damped-wave gauge").or(0.0).unit("1/L"),
        k("exponent", Number, "the power of det γ in μ_L's term")
            .or(0.5)
            .idle(&[need(When::NotZero("gauge.mu_l"), "has no effect without mu_l (it is the power of det γ in μ_L's term): give mu_l, or leave it out")]),
        k("fit_start", Bool, "at the start, ∂_t of lapse and shift are set so that C_a = H_a + Γ_a is 0 for this source; the metric and the extrinsic curvature stay").or_flag(false).idle(&[need_beyond_default(
            When::Any(&[When::Is("gauge.source", &["harmonic"]), When::NotZero("gauge.mu_l"), When::NotZero("gauge.mu_s")]),
            "has no effect here: with source = \"initial\", and without mu_l and mu_s, the start satisfies the constraint already",
        )]),
    ];
    pub const EVOLUTION: &[KeySpec] = &[
        k("formulation", Text, "the form of Einstein's equations").required().words(&["gh"]),
        T_END,
        COURANT.to(COURANT_MAX),
        DISSIPATION.or(0.1),
        k("difference_order", Integer, "order of the differences in space, 4 or 6; 6 is for a black hole at rest without spin, with the edge \"fixed\", on the processor").or_whole(4).from(4.0).to(6.0),
        k("join_order", Integer, "points per axis of the interpolation by which a finer box takes its edge from its parent, 4 or 6; 6 is for a black hole at rest without spin, on the processor")
            .or_whole(4)
            .from(4.0)
            .to(6.0)
            .idle(&[SEVERAL_LEVELS]),
        SHIFT_TERM.or_computed("true with [[excision]] scheme = \"copy\", else false"),
        k("damping", Table, "the damping of the constraints").always().keys(&[k("gamma0", Number, "the constraint damping γ₀, about 1/M")
            .or_computed("1/mass of the black hole")
            .must(When::Not("initial_data.kind", HOLES))
            .before(&[(Version(0, 17), Preset::Number(0.0))], When::Is("evolution.formulation", &["gh"]))
            .from(0.0)
            .unit("1/L")
            .why("it damps the constraints")]),
    ];
    pub const EXCISION: &[KeySpec] = &[
        EXCISED,
        k("radius", Number, "radius of the excised sphere about the black hole").required().above(0.0).unit("L"),
        k("from_horizon", Bool, "each horizon found sets the radius, to buffer × its mean radius, and the centre").or_flag(false).idle(&[need_beyond_default(
            When::Observed("horizon"),
            "has no effect without an [[observe]] of kind = \"horizon\" (the radius is set from the horizons it finds)",
        )]),
        k("buffer", Number, "the excised radius / the horizon's mean radius")
            .or(0.75)
            .above(0.0)
            .below(1.0)
            .idle(&[need(When::On(".from_horizon"), "has no effect without from_horizon = true: give it, or leave buffer out")]),
        k("scheme", Text, "copied time derivatives (Alcubierre & Brügmann 2001), or one-sided differences").or_word("copy").words(&["copy", "one_sided"]),
    ];
    pub const DEVICE: &[KeySpec] = ONE_CARD;
    const VELOCITY: KeySpec = k("velocity", Vec3, "its velocity, below light's").or_zeros().unit("c");
    pub const KERR_SCHILD: &[KeySpec] = &[HOLE_MASS, KERR_A, POSITION, VELOCITY];
    pub const HARMONIC_SCHWARZSCHILD: &[KeySpec] = &[HOLE_MASS, POSITION, VELOCITY];
    pub const METRIC_ERROR: &[KeySpec] = &[
        k("r_min", Number, "the shell's inner radius about the exact centre of the black hole").required().from(0.0).unit("L"),
        k("r_max", Number, "the shell's outer radius, inside the grid").required().above(0.0).unit("L"),
    ];
    pub const WAVE: &[KeySpec] = &[k("amplitude", Number, "the wave's amplitude").required().above(-1.0).below(1.0).why("from 1 on the wave's metric is singular")];
}

// ---- scalar–Gauss–Bonnet gravity (system = "scalar_gauss_bonnet")

pub(crate) mod sgb {
    use super::*;
    pub const GRID: &[KeySpec] = &[super::GRID[0], HOLE_POINTS.from(13.0).four_k(), HOLE_LEVELS];
    pub const BOUNDARY: &[KeySpec] = &[k("kind", Text, "the outer edge: outgoing waves").or_word("sommerfeld").words(&["sommerfeld"])];
    pub const THEORY: &[KeySpec] = &[
        k("lambda", Number, "λ of the coupling β(φ) = λφ").required().unit("L²"),
        k("switch_off", Numbers, "the coupling falls to 0 between these two radii, both inside the horizon").required().unit("L").only("scalar_scheme", &["centred"]),
        k("scalar_scheme", Text, "how the scalar is evolved: with its time derivative and centred differences, or with its derivative along the normal, differences that lean along the shift, and the complete coupling down to the excised sphere")
            .or_word("centred")
            .words(&["centred", "upwind"]),
    ];
    pub const GAUGE: &[KeySpec] = &[
        k("a_tilde", Number, "Ã of the auxiliary metrics of the modified gauge").or(0.2).from(0.0),
        k("a_hat", Number, "Â of the auxiliary metrics").or(0.4).from(0.0),
    ];
    pub const EVOLUTION: &[KeySpec] = &[
        T_END,
        COURANT.to(COURANT_MAX),
        DISSIPATION.or(0.5),
        SHIFT_TERM.or_flag(true),
        k("damping", Table, "the damping of the constraints").always().keys(&[k("kappa", Number, "the constraint damping").or_computed("1 / mass").from(0.0).unit("1/L").why("it damps the constraints")]),
    ];
    pub const EXCISION: &[KeySpec] = &[EXCISED, k("radius", Number, "radius of the excised sphere, between the ring singularity and the horizon").required().unit("L")];
    pub const DEVICE: &[KeySpec] = ONE_CARD;
    pub const KERR_SCHILD: &[KeySpec] = &[HOLE_MASS, KERR_A];
}
