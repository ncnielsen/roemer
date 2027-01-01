//! Suggestions: options of a run file for which this repository holds a measurement that another value is better for this kind of run. Said by
//! `roemer check` ([`RunFile::suggestions`]) and by nothing else; no run changes.
//!
//! A value is suggested only if a measurement compares it with the default, if the run is of the kind that was measured (the same system and kind of
//! object, with a spacing, a distance of the edge and a time within the measured range or at most twice beyond it), and if the file does not set the key
//! itself. What the value did worse is said beside it. An option that the run could use and that nobody has measured in a problem like it is only named
//! ([`RunFile::options_not_measured`]). What a warning says already ([`super::known_limits`], [`super::coarse_holes`]) is not said again.
//!
//! Every number in a text stands in the file that it names; the tests compare them. What became of each candidate:
//! `context_ai_assisted_development/08_documentation/plan_advice_0.20.md`.

use super::runfile::{InitialDataSpec, RunFile};
use crate::hydro::fluid_scheme::Reconstruction;
use crate::spacetime::z4c::{Formulation, Shift, Z4cParams};
use std::collections::BTreeSet;
use std::fmt;

/// An option with a value that was measured to be better than the default in a run of this kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Suggestion {
    /// The table of the run file, `"boundary"`.
    pub table: &'static str,
    /// The key in it, `"fall_off"`.
    pub key: &'static str,
    /// The value as it is written in a run file, `"3.0"`.
    pub value: &'static str,
    /// What it improved and by how much, in which problem, and what it costs.
    pub reason: &'static str,
    /// The files of the repository with the measurements.
    pub sources: &'static [&'static str],
}

impl Suggestion {
    /// The key and its value as in a run file: `[boundary] fall_off = 3.0`.
    pub fn setting(&self) -> String {
        format!("[{}] {} = {}", self.table, self.key, self.value)
    }

    /// The reason and where the measurements can be read.
    fn said(&self) -> String {
        let links: Vec<String> = self.sources.iter().map(|s| format!("https://github.com/ncnielsen/roemer/blob/main/{s}")).collect();
        format!("{} Measured in {}", self.reason, links.join(" and "))
    }
}

impl fmt::Display for Suggestion {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.setting(), self.said())
    }
}

/// The keys that a file gives, as paths with points.
/// They say who chose a value and not what is run: two files of the same run may differ in them, so they count in no comparison.
#[derive(Clone, Default)]
pub(crate) struct Given(BTreeSet<String>);

impl Given {
    pub fn of(root: &toml::Table) -> Self {
        fn walk(t: &toml::Table, at: &str, all: &mut BTreeSet<String>) {
            for (k, v) in t {
                let path = if at.is_empty() { k.clone() } else { format!("{at}.{k}") };
                if let Some(t) = v.as_table() {
                    walk(t, &path, all);
                }
                all.insert(path);
            }
        }
        let mut all = BTreeSet::new();
        walk(root, "", &mut all);
        Self(all)
    }
}

impl PartialEq for Given {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

const EDGE_LONG: Suggestion = Suggestion {
    table: "boundary",
    key: "fall_off",
    value: "3.0",
    reason: "the outer edge disturbs a hole at rest less. With the edge at 48 times the mass of a hole without spin, the lapse at the horizon, which should be 0.376, was off by 5.40e-5 with it and by 1.15e-2 with the default, \
             on average over the times from 300 to 400 masses. None of the five quantities that were compared was worse than with the default. That the mass of the horizon gains too is not shown for an edge this far away.",
    sources: &["verification/outer-edge/README.md"],
};

const EDGE_NEAR: Suggestion = Suggestion {
    reason: "the outer edge disturbs a hole at rest less. With the edge at 12 times the mass of a hole without spin, the irreducible mass changed by up to 0.0433 % with it and by 0.551 % with the default, \
             and with the edge at 6 by 0.254 and 2.23 %, each up to a time of 2.2 times the distance of the edge. Both were run on one grid only, with 8 cells per mass.",
    sources: &["verification/outer-distance/README.md"],
    ..EDGE_LONG
};

const EDGE_STAR: Suggestion = Suggestion {
    reason: "the outer edge disturbs a star at rest less. With the edge at 24 and a star of mass 1.400, the edge changed the central density by up to 0.071 % with it and by 1.19 % with the default, \
             up to a time of 2.2 times the distance of the edge; for a denser star it was 0.106 and 1.56 %. It does not cure the star's own drift: in another test with a distant edge the density rose by 0.695 % with it and by 0.688 % with the default, \
             which missed a criterion, so it is not counted as an improvement for stars in general. All these runs had reconstruction = \"wenoz\".",
    sources: &["verification/outer-distance/README.md", "verification/outer-edge/README.md"],
    ..EDGE_NEAR
};

const COUPLING_MC: Suggestion = Suggestion {
    table: "fluid",
    key: "coupling",
    value: "\"fourth_order\"",
    reason: "a star at rest keeps its central density better. With \"mc\" it was off by +0.50 % with the option and by -2.0 % without it at a finest spacing of 0.375, and by -0.99 and -9.4 % at 0.75, on average over the second half of a run to t_end = 50. \
             With the option this drift does not go on falling on finer grids, the momentum constraint was up to 43 % larger, and a step took 1.11 times as long on a processor; a star with \"wenoz\" took 1.38 times as long on a graphics card.",
    sources: &["verification/star-balance/fourth-order-metric/0.16/RESULTS.md", "verification/star-balance/fourth-order-metric/PLAN_0.18.md"],
};

const COUPLING_WENOZ: Suggestion = Suggestion {
    reason: "a star at rest keeps its central density better. With \"wenoz\" it was off by +0.83 % with the option and by -1.8 % without it at a finest spacing of 0.375, and by +0.40 and -8.9 % at 0.75, on average over the second half of a run to t_end = 50. \
             With the option this drift grows a little on finer grids instead of falling, the momentum constraint was up to 16 % larger, and a step took 1.07 times as long on a processor and 1.38 times on a graphics card.",
    ..COUPLING_MC
};

const COUPLING_FIELD: Suggestion = Suggestion {
    reason: "a magnetised star at rest keeps its central density better. At a finest spacing of 0.5 it fell by 0.62 % with the option and by 5.4 % without it up to t_end = 100, and the magnetic energy changed 0.74 times as much. \
             The Hamiltonian constraint was larger with the option, 1.67e-4 against 0.96e-4 at the end, and a step of a star without a field took 1.38 times as long on a graphics card.",
    sources: &["verification/star-balance/fourth-order-metric/PLAN_0.18.md"],
    ..COUPLING_MC
};

const WEAK_INSIDE: Suggestion = Suggestion {
    table: "evolution",
    key: "dissipation_weight",
    value: "\"sqrt_chi\"",
    reason: "a spinning hole at rest with few cells moves less by itself. With 8 cells of the finest spacing per mass it moved by 0.004 within a time of 100 with it and by 0.18 with the default, and with 10 cells and dissipation = 0.5 by 0.014 and 0.22. \
             It does not take the place of a finer grid: a hole with 4 cells still started to move. With 16 cells the constraints near the hole were up to 3.6 % larger with it. Its effect on gravitational waves was not measured.",
    sources: &["verification/dissipation-weight/README.md"],
};

/// What a rule finds.
enum Finding {
    Better(&'static Suggestion),
    /// The run could use the option, and nothing was measured in a problem like it.
    Open,
    /// The run cannot use the option, its file sets it, or it was measured in such a problem without a gain that could be named.
    Nothing,
}
use Finding::{Better, Nothing, Open};

/// One option: a value to try that is not the default, and what is known about it for a run that can use it.
struct Rule {
    table: &'static str,
    key: &'static str,
    /// (for trial runs; the tests put it into every run file that the option is named for)
    #[cfg_attr(not(test), allow(dead_code))]
    trial: &'static str,
    usable: fn(&RunFile) -> bool,
    known: fn(&RunFile, &Body) -> Finding,
}

const RULES: &[Rule] = &[
    Rule { table: "boundary", key: "fall_off", trial: "3.0", usable: has_the_default_edge, known: fall_off },
    Rule { table: "fluid", key: "coupling", trial: "\"fourth_order\"", usable: fluid_on_boxes, known: coupling },
    Rule { table: "evolution", key: "dissipation_weight", trial: "\"sqrt_chi\"", usable: |rf| evolved(rf) && rf.evolution.dissipation > 0.0, known: dissipation_weight },
    // (a hole without spin: the constraints near it did not fall, benchmarks/shift_weighted_dissipation; the shift of a universe is zero)
    Rule { table: "evolution", key: "dissipation_shift_weight", trial: "2.6666666666666665", usable: |rf| evolved(rf) && rf.cosmology.is_none(), known: |_, b| open_unless(matches!(b, Body::Hole(h) if !h.spins)) },
    // (noise on flat space: verification/algebraic-constraints; two stars from data: verification/neutron-star-merger)
    Rule { table: "evolution", key: "impose_algebraic_constraints", trial: "true", usable: evolved, known: |rf, _| open_unless(rf.initial_data == InitialDataSpec::Flat || rf.initial_data.imported().is_some()) },
    // (no form was better for a pair of holes, a star or flat space: verification/published-ricci)
    Rule {
        table: "evolution",
        key: "ricci_gamma",
        trial: "\"from_metric\"",
        usable: |rf| evolved(rf) && rf.gauge.params.formulation == Formulation::Z4c,
        known: |rf, b| open_unless(matches!(b, Body::Star(_) | Body::Pair) || rf.initial_data == InitialDataSpec::Flat),
    },
    // (a hole, a star: verification/ten-checks; universes: verification/cosmology-step)
    Rule {
        table: "evolution.damping",
        key: "divide_by_lapse",
        trial: "true",
        usable: |rf| evolved(rf) && rf.gauge.params.formulation.has_damping() && rf.gauge.params.damping.kappa1 > 0.0,
        known: |rf, b| open_unless(matches!(b, Body::Hole(_) | Body::Star(_)) || rf.cosmology.is_some()),
    },
    // (a hole without spin: 0.89 and 0.95 of the error, ruled out as its cause, verification/stationary-trumpet/SEARCH.md)
    Rule {
        table: "evolution",
        key: "join_order",
        trial: "6",
        usable: |rf| evolved(rf) && rf.grid.levels > 1 && !rf.initial_data.is_star(),
        known: |_, b| open_unless(matches!(b, Body::Hole(h) if !h.spins)),
    },
];

fn open_unless(measured: bool) -> Finding {
    if measured { Nothing } else { Open }
}

fn evolved(rf: &RunFile) -> bool {
    !rf.evolution.cowling
}

fn has_the_default_edge(rf: &RunFile) -> bool {
    evolved(rf) && !rf.grid.periodic && rf.cosmology.is_none() && rf.evolution.radpower().is_some()
}

/// The fluid lies in the cells between the points: not for a star on one level about the origin, nor for that of `xcts`.
fn fluid_on_boxes(rf: &RunFile) -> bool {
    let table = matches!(&rf.initial_data, InitialDataSpec::Tov { eos: Some(e), .. } if e.table.is_some());
    match &rf.initial_data {
        InitialDataSpec::Xcts(_) => false,
        InitialDataSpec::Tov { .. } => rf.grid.levels > 1 || rf.evolution.mhd.is_some() || table,
        data => data.is_star(),
    }
}

/// What the run is about, as far as the measurements tell runs apart.
enum Body {
    /// One puncture.
    Hole(Hole),
    Pair,
    /// One star.
    Star(Star),
    Other,
}

/// Lengths and times are in units of the mass.
struct Hole {
    spins: bool,
    /// At rest at the middle of the grid, in a run with the settings of the measurements.
    usual: bool,
    near: Surroundings,
}

struct Star {
    /// A polytrope with Γ = 2 like the measured ones, in equilibrium and at rest at the middle of the grid, with the settings of the measurements.
    usual: bool,
    /// It moves, falls in, or its spacetime is fixed. The coupling was measured there too, with gains and losses.
    disturbed: bool,
    near: Surroundings,
}

struct Surroundings {
    /// Half the width of the coarsest box.
    edge: f64,
    /// The finest spacing.
    spacing: f64,
    t_end: f64,
    /// A change of the lapse can come from the edge to the middle before the end.
    edge_is_felt: bool,
}

/// A little room for decimal numbers that do not come out exactly.
const ROUNDING: f64 = 1e-3;

fn within(v: f64, from: f64, to: f64) -> bool {
    v >= from * (1.0 - ROUNDING) && v <= to * (1.0 + ROUNDING)
}

/// K ρ_c of the star with which both the edge and the coupling were measured (K = 100, ρ_c = 1.28e-3). Twice of it is below the heaviest star's.
const STAR: f64 = 0.128;

impl Body {
    fn of(rf: &RunFile) -> Self {
        let g = &rf.grid;
        let finest = g.spacing / (1u64 << (g.levels - 1)) as f64;
        let half = (g.points - 1) as f64 / 2.0;
        // (the edge's own three points begin two cells inside)
        let felt = (half - 2.0) * g.spacing / std::f64::consts::SQRT_2 < rf.evolution.t_end;
        let near = |m: f64| Surroundings { edge: half * g.spacing / m, spacing: finest / m, t_end: rf.evolution.t_end / m, edge_is_felt: felt };
        let off = |p: [f64; 3]| (0..3).map(|a| (p[a] - g.centre[a]).abs()).fold(0.0, f64::max);
        let usual = usual_numerics(rf);
        match &rf.initial_data {
            InitialDataSpec::Punctures(p, _) if p.len() == 2 => Self::Pair,
            // (a hole with momentum is another problem)
            InitialDataSpec::Punctures(p, _) if p.len() == 1 && p[0].momentum == [0.0; 3] => {
                let p = &p[0];
                // (measured 0.02 to 0.06 of the mass off the middle)
                Self::Hole(Hole { spins: p.spin != [0.0; 3], usual: usual && off(p.position) <= 0.125 * p.mass, near: near(p.mass) })
            }
            InitialDataSpec::Tov { k, gamma, rho_c, pressure_factor, velocity, eos, .. } => {
                let disturbed = *pressure_factor != 1.0 || *velocity != 0.0 || rf.evolution.cowling;
                Self::star(*k, *gamma, *rho_c, eos.is_none(), disturbed, usual && off([0.0; 3]) <= g.spacing, near)
            }
            InitialDataSpec::Stars { gamma, stars, eos, .. } if stars.len() == 1 => {
                let s = &stars[0];
                Self::star(s.k, *gamma, s.rho_c, eos.is_none(), s.velocity != [0.0; 3] || rf.evolution.cowling, usual && off(s.position) <= g.spacing, near)
            }
            _ => Self::Other,
        }
    }

    fn star(k: f64, gamma: f64, rho_c: f64, polytrope: bool, disturbed: bool, usual: bool, near: impl Fn(f64) -> Surroundings) -> Self {
        let usual = usual && polytrope && gamma == 2.0 && !disturbed && within(k * rho_c, STAR / 2.0, STAR * 2.0);
        // (the mass is needed for a star like the measured ones only)
        let mass = if usual { crate::hydro::fluid3d::Tov::solve(k, gamma, rho_c).mass } else { 1.0 };
        Self::Star(Star { usual, disturbed, near: near(mass) })
    }
}

/// Z4c with the usual gauge and no option that the measured runs did not have; their κ₁ and η differed.
fn usual_numerics(rf: &RunFile) -> bool {
    let (p, usual) = (rf.gauge.params, Z4cParams::default());
    let driver = matches!(p.gauge.shift, Shift::GammaDriver { .. });
    let mut same = p;
    same.damping.kappa1 = usual.damping.kappa1;
    same.gauge.shift = usual.gauge.shift;
    // (κ₃ acts in CCZ4 only)
    same.damping.kappa3 = usual.damping.kappa3;
    driver && same == usual && p.damping.kappa1 > 0.0 && rf.sections.is_empty() && rf.grid.adaptive.is_none() && !rf.grid.periodic && evolved(rf)
}

fn fall_off(rf: &RunFile, body: &Body) -> Finding {
    match body {
        // (with a spin or a second hole no clear gain: verification/outer-distance/PLAN.md, verification/outer-edge/README.md)
        Body::Pair => Nothing,
        Body::Hole(h) if h.spins => Nothing,
        Body::Hole(Hole { usual: true, near: n, .. }) if n.edge_is_felt => {
            // edge 48, cells of 0.047, errors from t = 300 to 400
            if within(n.edge, 24.0, 96.0) && within(n.spacing, 0.0234, 0.094) && within(n.t_end, 300.0, 800.0) {
                Better(&EDGE_LONG)
            // edge 6 and 12, cells of 0.125, to 2.2 times the edge
            } else if within(n.edge, 3.0, 24.0) && within(n.spacing, 0.0625, 0.25) && n.t_end <= 4.4 * n.edge {
                Better(&EDGE_NEAR)
            } else {
                Open
            }
        }
        // edge 8.6 to 68.6, cells of 0.29 to 0.71, to 2.2 times the edge; on refined boxes, without a magnetic field
        Body::Star(Star { usual: true, near: n, .. })
            if n.edge_is_felt && fluid_on_boxes(rf) && rf.evolution.mhd.is_none() && within(n.edge, 8.57, 68.56) && within(n.spacing, 0.143, 1.43) && n.t_end <= 4.4 * n.edge =>
        {
            Better(&EDGE_STAR)
        }
        _ => Open,
    }
}

fn coupling(rf: &RunFile, body: &Body) -> Finding {
    let Body::Star(s) = body else { return Open };
    if s.disturbed {
        return Nothing;
    }
    // (a star of mass 1.400)
    let (h, t) = (s.near.spacing * 1.4, s.near.t_end * 1.4);
    let field = rf.evolution.mhd.is_some();
    // (the gain shrinks with the spacing, so nothing is said of finer grids than the measured ones)
    if !s.usual || !within(h, if field { 0.5 } else { 0.375 }, 1.0) || t > if field { 200.0 } else { 100.0 } * (1.0 + ROUNDING) {
        return Open;
    }
    match (rf.evolution.fluid_scheme.reconstruction, field) {
        (Reconstruction::WenoZ, true) => Better(&COUPLING_FIELD),
        (Reconstruction::WenoZ, false) => Better(&COUPLING_WENOZ),
        (Reconstruction::Mc, false) => Better(&COUPLING_MC),
        _ => Open,
    }
}

fn dissipation_weight(rf: &RunFile, body: &Body) -> Finding {
    let Body::Hole(h) = body else { return Open };
    if !(h.spins && h.usual) {
        return Open;
    }
    let (cells, sigma) = (1.0 / h.near.spacing, rf.evolution.dissipation);
    let strong = sigma > super::coarse_holes::DISSIPATION;
    // 8 cells with 0.1, 6.4 and 10 cells with 0.5; with 4 cells it was no cure
    let few = within(cells, 6.4, if strong { 20.0 } else { 9.9 });
    if few && sigma >= 0.05 && within(h.near.t_end, 20.0, 200.0) {
        return Better(&WEAK_INSIDE);
    }
    // (16 cells: neither better nor worse)
    open_unless(!strong && within(cells, 8.0, 32.0))
}

/// Of every rule whose option the run can use and its file does not set, what it finds.
fn findings(rf: &RunFile) -> Vec<(&'static Rule, Finding)> {
    let body = Body::of(rf);
    RULES.iter().filter(|r| (r.usable)(rf) && !rf.given.0.contains(&format!("{}.{}", r.table, r.key))).map(|r| (r, (r.known)(rf, &body))).collect()
}

pub(crate) fn suggestions(rf: &RunFile) -> Vec<Suggestion> {
    findings(rf).into_iter().filter_map(|(_, f)| if let Better(s) = f { Some(*s) } else { None }).collect()
}

pub(crate) fn not_measured(rf: &RunFile) -> Vec<String> {
    findings(rf).into_iter().filter(|(_, f)| matches!(f, Open)).map(|(r, _)| format!("[{}] {}", r.table, r.key)).collect()
}

/// The part "Suggestions" of `roemer check`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn lines(rf: &RunFile) -> Vec<String> {
    let found = rf.suggestions();
    let mut said = Vec::new();
    if found.is_empty() {
        said.push("no suggestions: no measurement of ours shows a better value of an option for a run like this one".to_string());
    } else {
        said.push("suggestions, each from a measurement of ours (the run stays as it is unless you write the line into its file):".to_string());
        for s in &found {
            said.push(format!("  {}", s.setting()));
            said.push(format!("    {}", s.said()));
        }
    }
    let open = rf.options_not_measured();
    if !open.is_empty() {
        said.push(format!("  not measured for a run like this one: {} (what they do: https://numericalsolution.com/docs/numerical-options.html)", open.join(", ")));
    }
    said
}

#[cfg(test)]
mod tests;
