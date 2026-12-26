//! The table of the run file's keys: one row for each key of the program's own tables, initial data and observers, of every system. The
//! rows of the pieces with a module of their own stand there: cosmology, neutrinos, the worldtube observer and the data of FUKA.
//!
//! A row says the name, type and unit of a key, its default, what values it may have, when it counts, and what it is. Nothing else in
//! the program lists keys: the reader, its messages, the check for keys without effect and the guide's list come from here
//! ([`super::keys`]).

use super::keys::{need, need_beyond_default, KeySpec, Need, When};
use super::KeyType::{self, *};
use crate::run::cards::MIN_BLOCK_POINTS;
use crate::run::machine::{CARD, COMPUTER, LINK};
use crate::spacetime::z4c::DEFAULT_ETA;

const fn k(name: &'static str, ty: KeyType, doc: &'static str) -> KeySpec {
    KeySpec::new(name, ty).doc(doc)
}

// ---- conditions that several keys share

const FROZEN_SPACETIME: Need = need(When::Off("evolution.cowling"), "has no effect with [evolution] cowling = true (the spacetime is not evolved): leave it out");
const ON_A_GPU: &[Need] = &[need_beyond_default(When::Is("device.kind", &["gpu"]), "needs kind = \"gpu\"")];
const ON_A_GPU_EVEN_DEFAULT: &[Need] = &[need(When::Is("device.kind", &["gpu"]), "needs kind = \"gpu\"")];
const A_FIELD: &[Need] = &[need(When::On("fluid.mhd"), "needs mhd = true (the keys of the magnetic field)")];
const FIELD_SHAPE: &[Need] = &[need(When::Given(&["fluid.a_b", "fluid.b_max", "fluid.e_mag"]), "has no effect without an initial field (it is that field's shape): give a_b, b_max or e_mag, or leave it out")];
const POLYTROPE: &[Need] = &[need(When::Is("fluid.eos", &["polytrope"]), "describes the single polytrope: leave it out with [fluid] eos or [fluid.eos]")];
const A_PROFILE: &[Need] = &[need(When::Given(&["fluid.atmosphere.profile"]), "bounds or extends the radial profile: it needs profile = { r0 = …, power = … }")];
const DAMPED: &[Need] = &[need(When::Not("evolution.formulation", &["bssn"]), "is for the Z4 formulations: BSSN (formulation = \"bssn\") has no constraint damping")];
const OWN_LAPSE: Need = need(When::Not("initial_data.kind", &["tov", "stars", "boson_star", "proca_star"]), "has no effect with this kind of initial data: the run starts with their lapse and shift; leave it out");
const COMMON: &[Need] = &[need(When::CommonHorizon, "has no effect here: it belongs to the search for the common horizon of two or more black holes (without the key puncture)")];
const COLLAPSE: &[Need] = &[need(When::FluidOnBoxes, "has no effect here: it belongs to the search in a star on refined levels")];

// ---- the main reader's tables

pub(crate) const GRID: &[KeySpec] = &[
    k("spacing", Number, "spacing of the coarsest level").required().above(0.0).unit("L"),
    k("points", Integer, "points per side of a box; 4k + 1 with refined levels").required().from(9.0),
    k("levels", Integer, "nested boxes, the spacing halved from each to the next").or_whole(1).from(1.0),
    k("centre", Vec3, "centre of the boxes").or_zeros().unit("L").idle(&[
        need_beyond_default(When::NotPointStar, "has no effect for a star on one level (its grid is centred on the star): leave it out, or use levels ≥ 2"),
        need_beyond_default(When::NotCosmology, "has no effect in a cosmological run (its box goes from 0 on along each axis): leave it out"),
    ]),
    k("boundary", Text, "the outer edge: open, or repeating after points × spacing").or_word("radiative").words(&["radiative", "periodic"]),
    k("follow", Integer, "the refined boxes follow this puncture or star, or the mean of all").from(1.0).words(&["mean"]),
    k("follow_from", Integer, "the first refined level that moves (1: every refined level)")
        .or_whole(1)
        .idle(&[need(When::Given(&["grid.follow"]), "has no effect without follow: give [grid] follow, or leave follow_from out")]),
    k("chains", Table, "one box per puncture or star on the finer levels, each following it").keys(CHAINS),
    k("adaptive", Table, "adaptive refinement: the boxes of the finer levels are laid out anew from a criterion").keys(ADAPTIVE),
];
const CHAINS: &[KeySpec] = &[
    k("from", Integer, "levels from this one on hold one box per puncture or star (1: every refined level)").required().from(1.0),
    k("points", Integer, "points per side of those boxes").or_computed("[grid] points").from(9.0).four_k(),
    k("common_points", Integer, "points per side of the last single box above the chains (from ≥ 2)").or_computed("[grid] points").from(9.0).four_k(),
];
const ADAPTIVE: &[KeySpec] = &[
    k("every", Integer, "coarse steps between two regrids").or_whole(4).from(1.0),
    k("criterion", Text, "what tags a point").or_word("chi_gradient").words(&["chi_gradient", "lapse_gradient", "chi_second", "lapse_second", "none"]),
    k("threshold", Number, "a point whose undivided difference exceeds this needs the next finer level")
        .or(0.02)
        .above(0.0)
        .idle(&[need(When::Not("grid.adaptive.criterion", &["none"]), "has no effect with criterion = \"none\": leave it out")]),
    k("from", Integer, "the coarsest level rebuilt").or_computed("[grid.chains] from, else 1").from(1.0),
    k("buffer", Integer, "parent cells added around every cluster of tagged points").or_whole(2),
    k("min_box", Integer, "fewest points per side of a box").or_whole(9).from(9.0).four_k(),
    k("max_box", Integer, "most points per side of a cluster before it is cut (0: no limit)").or_whole(0),
    k("max_boxes", Integer, "most boxes per level").or_whole(8).from(1.0),
    k("efficiency", Number, "least fraction of tagged points in a box").or(0.7).above(0.0).to(1.0),
    k("puncture_points", Integer, "each puncture also tags a box of this many points").or_computed("[grid.chains] points, else 0").from(9.0).four_k().or_zero(),
];

pub(crate) const GAUGE: &[KeySpec] = &[
    k("lapse", Text, "the slicing condition").or_word("1+log").words(&["1+log", "harmonic", "frozen"]).idle(&[FROZEN_SPACETIME]),
    k("shift", Text, "the shift condition").or_word("gamma-driver").words(&["gamma-driver", "harmonic", "frozen"]).idle(&[FROZEN_SPACETIME]),
    k("eta", Number, "damping of the Gamma driver")
        .or(DEFAULT_ETA)
        .unit("1/L")
        .idle(&[need(When::Is("gauge.shift", &["gamma-driver"]), "has no effect with this shift (it damps the Gamma driver, shift = \"gamma-driver\"): leave it out"), FROZEN_SPACETIME]),
    k("initial", Text, "the lapse at the start, with zero shift; or the data's own lapse and shift (xcts, lorene, fuka, fuka_hole)")
        .or_computed("\"from-data\" for data that have a lapse and shift, else \"one\"")
        .words(&["one", "pre-collapsed", "from-data"])
        .idle(&[OWN_LAPSE]),
];

const T_END: KeySpec = k("t_end", Number, "the run ends here").required().above(0.0).unit("L").why("the run must end at a positive time");
const COURANT: KeySpec = k("courant", Number, "time step / spacing, both of the coarsest level").or(0.25).above(0.0);
const DISSIPATION: KeySpec = k("dissipation", Number, "the Kreiss–Oliger factor of the dissipation").from(0.0).why("below 0 it amplifies the shortest waves; 0.1 to 0.5 is usual");

pub(crate) const EVOLUTION: &[KeySpec] = &[
    T_END,
    COURANT.to(0.5),
    DISSIPATION.or(0.1).to(1.0).idle(&[FROZEN_SPACETIME]),
    k("dissipation_shift_weight", Number, "adds this times |βⁱ| to the dissipation along xⁱ (0: off)")
        .or(0.0)
        .from(0.0)
        .to(10.0)
        .words(&["8/3"])
        .why("8/3 is the value for fourth-order operators")
        .idle(&[FROZEN_SPACETIME]),
    k("cowling", Bool, "stars: the spacetime stays fixed, only the fluid evolves")
        .or_flag(false)
        .needs(&[need_beyond_default(When::Fluid, "applies to fluids (initial_data kind = \"tov\", \"stars\", \"lorene\", \"fuka\", or \"xcts\" with a star) only")]),
    k("formulation", Text, "the form of Einstein's equations").or_word("z4c").words(&["z4c", "ccz4", "z4cc", "bssn"]).idle(&[FROZEN_SPACETIME]),
    k("damping", Table, "the constraint damping of the Z4 formulations").keys(DAMPING).idle(&[FROZEN_SPACETIME]),
    k("impose_algebraic_constraints", Bool, "det γ̃ = 1 and tr Ã = 0 after every step").or_flag(false).idle(&[FROZEN_SPACETIME]),
    k("ricci_gamma", Text, "which Γ stands without a derivative in the conformal Ricci tensor (\"from-metric\": as published)")
        .or_word("evolved")
        .words(&["evolved", "from-metric"])
        .needs(&[need(When::Is("evolution.formulation", &["z4c"]), "is a choice of formulation = \"z4c\" only: leave it out")])
        .idle(&[FROZEN_SPACETIME]),
    k("dissipation_weight", Text, "\"sqrt-chi\": the dissipation times √χ at each point").or_word("one").words(&["one", "sqrt-chi"]).idle(&[
        need_beyond_default(
            When::Any(&[When::NotZero("evolution.dissipation"), When::NotZero("evolution.dissipation_shift_weight"), When::On("evolution.cowling")]),
            "has no effect with dissipation = 0 (there is no dissipation to weight): leave it out, or give a dissipation",
        ),
        FROZEN_SPACETIME,
    ]),
    k("outer_edge", Text, "the condition at an open box's outer edge: the Sommerfeld condition with the interior's own rate of change, or alone")
        .or_word("interior-rate")
        .words(&["interior-rate", "sommerfeld"])
        .idle(&[need(When::Not("grid.boundary", &["periodic"]), "has no effect with [grid] boundary = \"periodic\" (the box has no edge): leave it out"), FROZEN_SPACETIME]),
    k("join_order", Integer, "runs without a fluid: points per axis of the interpolation by which a finer box takes its edge from its parent, 4 or 6")
        .or_whole(4)
        .from(4.0)
        .to(6.0)
        .idle(&[need(When::Above("grid.levels", 1.0), "has no effect with one level (nothing is joined): leave it out, or use [grid] levels ≥ 2")]),
];
const DAMPING: &[KeySpec] = &[
    k("kappa1", Number, "κ₁ of the constraint damping").or(0.02).unit("1/L").needs(DAMPED),
    k("kappa2", Number, "κ₂ of the constraint damping").or(0.0).needs(DAMPED),
    k("divide_by_lapse", Bool, "κ₁/α in the place of κ₁").or_flag(false).needs(DAMPED).idle(&[need_beyond_default(
        When::NotZero("evolution.damping.kappa1"),
        "has no effect with kappa1 = 0 (there is no damping to divide): leave it out, or give a kappa1",
    )]),
];

pub(crate) const DEVICE: &[KeySpec] = &[
    DEVICE_KIND,
    k("ram_expansion", TextOrFalse, "stars on refinement trees: the work arrays pooled, and the coarse boxes in host memory when the tree does not fit the card")
        .or_flag(false)
        .words(&["auto"])
        .needs(ON_A_GPU),
    k("memory_budget_gb", Number, "the card's memory to plan the tree for, in place of its free memory less 1 GB")
        .above(0.0)
        .unit("GB")
        .needs(&[need(When::Is("device.ram_expansion", &["auto"]), "needs ram_expansion = \"auto\"")]),
    GPUS,
    BLOCK_POINTS,
    COMPUTERS,
    MACHINE,
];
const DEVICE_KIND: KeySpec = k("kind", Text, "where the run is computed").or_word("cpu").words(&["cpu", "gpu"]);
const GPUS: KeySpec = k("gpus", IntegerOrIntegers, "how many cards, \"all\" of them, or a list of their numbers").or_whole(1).needs(ON_A_GPU_EVEN_DEFAULT);
const BLOCK_POINTS: KeySpec =
    k("block_points", Integer, "about how many points per side a block of a box has on several cards").or_computed("chosen for the cards").from(MIN_BLOCK_POINTS as f64).needs(ON_A_GPU_EVEN_DEFAULT);
const COMPUTERS: KeySpec =
    k("computers", Texts, "black holes and Maxwell fields: another computer whose cards take part, as [\"192.168.1.2:4040\"], where `roemer assist` listens").needs(ON_A_GPU_EVEN_DEFAULT);
const MACHINE: KeySpec = k("machine", TextOrTable, "numbers of the cards and connections given in place of measured ones: a file, or tables")
    .or_computed("measured")
    .keys(MACHINE_TABLES)
    .needs(ON_A_GPU_EVEN_DEFAULT);

/// The tables of `[device] machine`, also of the file it names.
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

pub(crate) const CHECKPOINT: &[KeySpec] =
    &[k("keep_last", Bool, "a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (`roemer run --from`)").or_flag(false)];

pub(crate) const FLUID: &[KeySpec] = &[
    k("eos", TextOrTable, "the equation of state: the polytrope of k and gamma, a named one, or a table [fluid.eos]")
        .or_word("polytrope")
        .words(&["polytrope", "sly", "apr4", "fps", "wff1", "eng", "mpa1", "ms1", "ms1b", "h4", "alf2", "gamma2"])
        .keys(EOS),
    GAMMA_TH,
    k("reconstruction", Text, "reconstruction at the cell faces").or_word("mc").words(&["mc", "wenoz", "ppm", "mp5"]),
    k("riemann", Text, "the Riemann solver (with a magnetic field \"hlle\" only)").or_word("hlle").words(&["hlle", "hllc"]),
    k("positivity", Bool, "the positivity-preserving flux limiter of the rest-mass density").or_flag(false),
    k("prolongation", Text, "refined grids: how a box's ghost cells come from its parent")
        .or_word("mc")
        .words(&["mc", "minmod"])
        .idle(&[need(When::NotPointStar, "has no effect for a star on one level (nothing is prolonged): leave it out, or use [grid] levels ≥ 2")]),
    k("excision_lapse", Number, "inside an apparent horizon the fluid is held at the atmosphere where the lapse is below this (0: off)").or(crate::hydro::fluid3d::DEFAULT_EXCISION_LAPSE).from(0.0).below(1.0),
    k("atmosphere", Table, "how the atmosphere is held").keys(ATMOSPHERE),
    k("mhd", Bool, "the magnetic field (ideal GRMHD)").or_flag(false),
    k("a_b", Number, "the initial field by its amplitude A_b").needs(A_FIELD),
    k("b_max", Number, "... or by its largest |B|").from(0.0).unit("1/L").needs(A_FIELD),
    k("e_mag", Number, "... or by its energy").from(0.0).unit("L").needs(A_FIELD),
    k("p_cut", Number, "P_cut of the initial field / the star's central pressure").or(0.04).from(0.0).below(1.0).needs(A_FIELD).idle(FIELD_SHAPE),
    k("n_s", Number, "the exponent of A_φ ∝ max(P − P_cut, 0)^n_s").or(2.0).from(1.0).needs(A_FIELD).idle(FIELD_SHAPE),
    k("xi", Number, "damping of the generalised Lorenz gauge").or_computed("1.5 / the coarsest time step").from(0.0).unit("1/L").needs(A_FIELD),
    k("w_max", Number, "cap of the Lorentz factor after the recovery (0: none)").or(10.0).above(1.0).or_zero().needs(A_FIELD),
    k("p_limits", Bool, "the limits of the pressure after the recovery").or_flag(true).needs(A_FIELD),
    k("a_outer", Text, "the vector potential in the outermost ghost cells").or_word("extrapolate").words(&["extrapolate", "gradient", "fixed"]).needs(A_FIELD),
];
const GAMMA_TH: KeySpec = k("gamma_th", Number, "Γ of the thermal part of a piecewise-polytropic equation of state").or(1.75).above(1.0).below(3.0).needs(&[
    need(When::Not("fluid.eos", &["polytrope"]), "applies to a piecewise-polytropic eos only (the polytrope is evolved as an ideal gas with its own gamma)"),
    need(When::Not("fluid.eos.kind", &["tabulated"]), "applies to a piecewise-polytropic eos only (a table has its own thermal part)"),
]);
const EOS: &[KeySpec] = &[
    k("kind", Text, "pieces of your own, or a table (a named equation of state stands in [fluid] eos itself)").required().words(&["piecewise", "tabulated"]),
    k("k0", Number, "K of the first piece").required().only("kind", &["piecewise"]),
    k("gammas", Numbers, "Γ of each piece").required().only("kind", &["piecewise"]),
    k("densities", Numbers, "the densities between the pieces").unit("L⁻²").only("kind", &["piecewise"]),
    k("table", Text, "a stellarcollapse.org table (HDF5)").required().only("kind", &["tabulated"]),
    k("cold_temperature", Number, "the stars' temperature").or(0.01).above(0.0).unit("MeV").only("kind", &["tabulated"]),
    k("atm_temperature", Number, "the atmosphere's temperature").or(0.01).above(0.0).unit("MeV").only("kind", &["tabulated"]),
    k("atm_ye", Number, "the atmosphere's electron fraction").or_computed("β-equilibrium at its density").only("kind", &["tabulated"]),
];
pub(crate) const ATMOSPHERE: &[KeySpec] = &[
    k("rho_atm", Number, "the atmosphere's density").or(1e-10).above(0.0).unit("L⁻²"),
    k("threshold", Number, "a cell with D at or below this × rho_atm is reset").or(100.0).from(1.0),
    k("reset_below", Number, "failed recoveries below this density become atmosphere").or_computed("1e4 rho_atm").above(0.0).unit("L⁻²"),
    k("cold_below", Number, "failed recoveries below this density take the cold recovery").or_computed("1e6 rho_atm").above(0.0).unit("L⁻²"),
    k("pressure_floor", Number, "the lowest pressure of the recovery").or(1e-16).above(0.0).unit("L⁻²"),
    k("profile", Table, "a floor that falls off as (r0/r)^power beyond r0").keys(&[
        k("r0", Number, "where the fall begins").required().above(0.0).unit("L"),
        k("power", Number, "its power").required().from(0.0),
    ]),
    k("failed_recovery", Text, "what a failed recovery below reset_below keeps").or_computed("\"keep_density\"; with a magnetic field \"atmosphere\"").words(&["keep_density", "atmosphere"]),
    k("rho_floor", Number, "the profile never falls below this density, or the table's lowest").above(0.0).words(&["table"]).unit("L⁻²").needs(A_PROFILE),
    k("temperature_power", Number, "with a table: the atmosphere's temperature falls as (r0/r)^this beyond r0").above(0.0).needs(A_PROFILE),
];

pub(crate) const ID_TABLE: &[KeySpec] = &[k("kind", Text, "what the run starts from").required()];
pub(crate) const OBSERVE: &[KeySpec] = &[k("kind", Text, "what is measured").required(), EVERY.or(1.0)];
const EVERY: KeySpec = k("every", Number, "the time between two outputs").above(0.0).unit("L").why("the time between outputs must be positive");

// ---- initial data

const POSITION: KeySpec = k("position", Vec3, "its place at the start; needed with two or more bodies").or_zeros().unit("L");
const VELOCITY: KeySpec = k("velocity", Vec3, "its velocity, below 0.9 of light's").or_zeros().unit("c");
const PHASE: KeySpec = k("phase", Number, "the phase of the field at the start").or(0.0);
const POLYTROPE_K: KeySpec = k("k", Number, "K of p = K ρ^Γ").or(100.0).above(0.0).needs(POLYTROPE);
const POLYTROPE_GAMMA: KeySpec = k("gamma", Number, "Γ of p = K ρ^Γ").or(2.0).above(1.0).needs(POLYTROPE);
const RHO_C: KeySpec = k("rho_c", Number, "the central rest-mass density").required().above(0.0).unit("L⁻²");

const PUNCTURE: &[KeySpec] = &[
    k("mass", Number, "the bare mass").required().above(0.0).unit("L"),
    POSITION,
    k("momentum", Vec3, "the Bowen–York momentum").or_zeros().unit("L"),
    k("spin", Vec3, "the Bowen–York spin, an angular momentum").or_zeros().unit("L²"),
];
pub(crate) const PUNCTURES: &[KeySpec] = &[
    k("puncture", Tables, "the black holes, one table each").required().keys(PUNCTURE),
    k("solver", Text, "how the constraint of holes with momentum or spin is solved").or_computed("\"spectral\" for one or two such holes, else \"finite-difference\"").words(&["finite-difference", "spectral"]),
    k("n_a", Integer, "spectral: collocation points in A").or_whole(40).from(4.0).to(64.0),
    k("n_b", Integer, "spectral: collocation points in B").or_whole(40).from(4.0).to(64.0),
    k("n_phi", Integer, "spectral: collocation points in φ").or_whole(16).from(1.0).to(64.0),
];
pub(crate) const TOV: &[KeySpec] = &[
    POLYTROPE_K,
    POLYTROPE_GAMMA,
    RHO_C,
    k("pressure_factor", Number, "the initial pressure times this").or(1.0).above(0.5).below(1.5),
    k("radial_velocity", Number, "a radial velocity a·r/R inside the star, a at its surface").or(0.0).above(-0.5).below(0.5).unit("c"),
];
pub(crate) const STARS: &[KeySpec] = &[POLYTROPE_GAMMA, k("star", Tables, "the stars, one table each").required().keys(&[POLYTROPE_K, RHO_C, POSITION, VELOCITY])];
pub(crate) const XCTS: &[KeySpec] = &[
    k("puncture", Tables, "black holes, one table each").keys(PUNCTURE),
    k("star", Table, "or a star at the centre").keys(&[POLYTROPE_K, POLYTROPE_GAMMA, RHO_C]),
    k("omega", Vec3, "angular velocity of the frame: the shift becomes Ω × r far away").or_zeros().unit("1/L"),
    k("lapse_at_puncture", Number, "the lapse at the punctures").or(0.0).from(0.0).to(1.0).idle(&[
        need(When::Absent("initial_data.star"), "has no effect with a star (it is the black holes' punctures' lapse): leave it out"),
        need(When::Not("gauge.initial", &["one", "pre-collapsed"]), "has no effect without the solve's own lapse ([gauge] initial = \"from-data\", the default of this kind): leave one of the two out"),
    ]),
    k("tolerance", Number, "Newton's method ends when the largest update is below this").or(1e-10).above(0.0).below(1e-3),
];
/// The stars' centres of imported data (`star_centre`).
pub(crate) const STAR_CENTRE: &[KeySpec] = &[k("position", Vec3, "the centre of a star").or_zeros().unit("L")];
pub(crate) const LORENE: &[KeySpec] = &[
    k("file", Text, "the values of lorene-export").required(),
    k("star_centre", Tables, "the two stars' centres, for boxes that follow them").keys(STAR_CENTRE),
];
pub(crate) const BOSON_STAR: &[KeySpec] = &[
    k("potential", Text, "V(|φ|²): |φ|², with ½λ|φ|⁴ added, or |φ|²(1 − 2|φ|²/σ₀²)²").or_word("mini").words(&["mini", "self-interacting", "solitonic"]),
    k("lambda", Number, "λ of the self-interacting potential").required().only("potential", &["self-interacting"]),
    k("sigma0", Number, "σ₀ of the solitonic potential").required().above(0.0).only("potential", &["solitonic"]),
    k("superposition", Text, "how two stars are put together (\"adjusted\": Helfer et al. 2021, eq. 45)").or_computed("\"adjusted\" for two stars, else \"plain\"").words(&["adjusted", "plain"]),
    DR,
    k("star", Tables, "the stars, one table each").required().keys(&[k("central_amplitude", Number, "A(0) of φ = A(r) e^{i(ωt + phase)}").required().above(0.0), POSITION, VELOCITY, PHASE]),
];
pub(crate) const PROCA_STAR: &[KeySpec] = &[
    k("kappa", Number, "damping rate of the Gauss constraint").or(1.0).from(0.0),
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
    &[LEVEL, k("r_in", Number, "inner radius of the shell").or(0.0).unit("L"), k("r_out", Number, "its outer radius").or_computed("0.8 × the level's half-width").unit("L").endless()];
pub(crate) const ADM: &[KeySpec] = &[RADIUS.or_computed("0.8 × the coarsest half-width, at most 4 cells from its face"), RINGS.or_computed("48")];
pub(crate) const PSI4: &[KeySpec] = &[RADIUS.or_computed("0.8 × the coarsest half-width, at most 6 cells from its face"), RINGS.or_computed("48")];
pub(crate) const WAVES: &[KeySpec] = &[
    k("radii", Numbers, "radii of the spheres").or_computed("one, as psi4's radius").unit("L"),
    k("l_max", Integer, "the highest l of the modes").or_whole(4),
    RINGS.or_computed("48, or 2 l_max + 4 if that is more"),
];
pub(crate) const HORIZON: &[KeySpec] = &[
    LEVEL,
    k("puncture", Integer, "the search is about this puncture, as it moves").or_computed("about the centre; the common horizon of several holes"),
    k("r0", Number, "the first search starts at 1.3 × this radius").or(1.0).unit("L"),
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
    k("placement", Text, "how the tracers are placed: by rest mass, on a lattice, or where you say").or_computed("by which of count, points and positions is given").words(&["mass", "lattice", "positions"]),
    k("count", Integer, "how many tracers, placed by rest mass").from(1.0).idle(&[need(When::Placed(&["mass"]), PLACED)]),
    k("rho_min", Number, "only where the density is above this").or_computed("100 rho_atm by mass, none on a lattice").unit("L⁻²").idle(&[need(When::Placed(&["mass", "lattice"]), PLACED)]),
    k("box_min", Vec3, "a corner of the lattice").unit("L").idle(&[need(When::Placed(&["lattice"]), PLACED)]),
    k("box_max", Vec3, "the opposite corner").unit("L").idle(&[need(When::Placed(&["lattice"]), PLACED)]),
    k("points", IntegerOrVec3, "points of the lattice, along every axis or along each").from(1.0).idle(&[need(When::Placed(&["lattice"]), PLACED)]),
    k("positions", Vec3s, "the tracers' places").unit("L").idle(&[need(When::Placed(&["positions"]), PLACED)]),
    k("integrate_every", Integer, "coarse steps between two moves of the tracers").or_whole(1).from(1.0),
    k("unbound", Text, "when a tracer counts as unbound: −h u_t > 1 or −u_t > 1").or_word("bernoulli").words(&["bernoulli", "geodesic"]),
];
const PLACED: &str = "has no effect with this placement of the tracers (\"mass\" takes count and rho_min; \"lattice\" points, box_min, box_max and rho_min; \"positions\" positions)";

// ---- the generalized harmonic system ([evolution] formulation = "gh")

/// The largest `points` and `levels` of these two systems (more fit no computer, and spacings below 2⁻⁵⁹ no `f64` coordinate).
const POINTS_MAX: f64 = 100_000.0;
const LEVELS_MAX: f64 = 60.0;
/// Their largest `courant`: a gauge wave ran 600 steps with 0.75 and stopped with values that are not finite after 28 steps with 0.8
/// (dissipation 0.1; the usual value is 0.25).
const COURANT_MAX: f64 = 0.75;

/// Numbers here are whole also when they are written `17.0`.
const WHOLE_POINTS: KeySpec = k("points", Number, "points per side of every box; 4k + 1 with refined levels").required().whole().to(POINTS_MAX);
const WHOLE_LEVELS: KeySpec = k("levels", Number, "nested boxes, the spacing halved from each to the next").or_whole(1).whole().from(1.0).to(LEVELS_MAX);
const HOLE_MASS: KeySpec = k("mass", Number, "the mass").required().above(0.0).unit("L");
const HOLE_SPIN: KeySpec = k("spin", Number, "the spin's length a, along z; below the mass").or(0.0).unit("L");
const ONE_CARD: &[KeySpec] = &[DEVICE_KIND, GPUS, BLOCK_POINTS, COMPUTERS, MACHINE];
const EVERY_GIVEN: &[KeySpec] = &[k("kind", Text, "what is measured").required(), EVERY.required()];

pub(crate) mod gh {
    use super::*;
    pub const GRID: &[KeySpec] = &[
        super::GRID[0],
        WHOLE_POINTS.from((2 * crate::spacetime::gh::grid::BAND + 5) as f64),
        WHOLE_LEVELS,
        k("centre", Vec3, "centre of the boxes").or_zeros().unit("L"),
        k("boundary", Text, "the outer edge: outgoing waves, or its first values kept").or_computed("\"fixed\" for a black hole at rest, else \"radiative\"").words(&["radiative", "fixed"]),
        k("follow", Bool, "the refined boxes follow the black hole").or_flag(false).idle(&[
            need_beyond_default(When::Above("grid.levels", 1.0), FOLLOW),
            need_beyond_default(When::Is("initial_data.kind", &["kerr_schild"]), FOLLOW),
        ]),
    ];
    const FOLLOW: &str = "has no effect here: the boxes of levels ≥ 2 follow a black hole (levels ≥ 2 and kind = \"kerr_schild\")";
    pub const EVOLUTION: &[KeySpec] = &[
        k("formulation", Text, "the form of Einstein's equations").required().words(&["gh"]),
        T_END,
        COURANT.to(COURANT_MAX),
        DISSIPATION.or(0.1),
        k("gh", Table, "constraint damping and gauge source").keys(&[
            k("gamma0", Number, "the constraint damping γ₀, about 1/M").or(0.0).from(0.0).unit("1/L").why("it damps the constraints"),
            k("gauge_source", Text, "H_a: that of the data, kept, or zero").or_word("initial").words(&["initial", "harmonic"]),
            k("mu_l", Number, "μ_L of the damped-wave gauge (Lindblom & Szilágyi 2009)").or(0.0).unit("1/L"),
            k("mu_s", Number, "μ_S of the damped-wave gauge").or(0.0).unit("1/L"),
            k("exponent", Number, "the power of det γ in μ_L's term")
                .or(0.5)
                .idle(&[need(When::NotZero("evolution.gh.mu_l"), "has no effect without mu_l (it is the power of det γ in μ_L's term): give mu_l, or leave it out")]),
            SHIFT_TERM.or_computed("true with [excision] scheme = \"copy\", else false"),
        ]),
    ];
    pub const EXCISION: &[KeySpec] = &[
        k("radius", Number, "radius of the excised sphere about the black hole").required().above(0.0).unit("L"),
        k("from_horizon", Bool, "each horizon found sets the radius, to buffer × its mean radius, and the centre").or_flag(false).idle(&[need_beyond_default(
            When::Observed("horizon"),
            "has no effect without an [[observe]] of kind = \"horizon\" (the radius is set from the horizons it finds)",
        )]),
        k("buffer", Number, "the excised radius / the horizon's mean radius")
            .or(0.75)
            .above(0.0)
            .below(1.0)
            .idle(&[need(When::On("excision.from_horizon"), "has no effect without from_horizon = true: give it, or leave buffer out")]),
        k("scheme", Text, "copied time derivatives (Alcubierre & Brügmann 2001), or one-sided differences").or_word("copy").words(&["copy", "one_sided"]),
    ];
    pub const DEVICE: &[KeySpec] = ONE_CARD;
    pub const OBSERVE: &[KeySpec] = EVERY_GIVEN;
    pub const KERR_SCHILD: &[KeySpec] = &[HOLE_MASS, HOLE_SPIN, POSITION, k("velocity", Vec3, "its velocity, below light's").or_zeros().unit("c")];
    pub const WAVE: &[KeySpec] = &[k("amplitude", Number, "the wave's amplitude").required().above(-1.0).below(1.0).why("from 1 on the wave's metric is singular")];
}
const SHIFT_TERM: KeySpec = k("shift_term", Bool, "a term against the growth of the shortest waves inside the horizon");

// ---- scalar–Gauss–Bonnet gravity ([evolution] formulation = "sgb")

pub(crate) mod sgb {
    use super::*;
    pub const GRID: &[KeySpec] = &[super::GRID[0], WHOLE_POINTS.from(13.0).four_k(), WHOLE_LEVELS];
    pub const EVOLUTION: &[KeySpec] = &[
        k("formulation", Text, "the equations").required().words(&["sgb"]),
        T_END,
        COURANT.to(COURANT_MAX),
        DISSIPATION.or(0.5),
        k("sgb", Table, "the theory and its gauge").required().keys(&[
            k("lambda", Number, "λ of the coupling β(φ) = λφ").required().unit("L²"),
            k("a_tilde", Number, "Ã of the auxiliary metrics of the modified gauge").or(0.2).from(0.0),
            k("a_hat", Number, "Â of the auxiliary metrics").or(0.4).from(0.0),
            k("kappa", Number, "the constraint damping, 0 or negative").or_computed("−1 / mass").to(0.0).unit("1/L").why("it damps the constraints"),
            SHIFT_TERM.or_flag(true),
        ]),
    ];
    pub const EXCISION: &[KeySpec] = &[
        k("radius", Number, "radius of the excised sphere, between the ring singularity and the horizon").required().unit("L"),
        k("switch_off", Numbers, "the coupling falls to 0 between these two radii, both inside the horizon").required().unit("L"),
    ];
    pub const DEVICE: &[KeySpec] = ONE_CARD;
    pub const OBSERVE: &[KeySpec] = EVERY_GIVEN;
    pub const KERR_SCHILD: &[KeySpec] = &[HOLE_MASS, HOLE_SPIN];
}
