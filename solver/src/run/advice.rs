//! Suggestions: options of a run file for which this repository holds a measurement that another value is better for this kind of run. Said by
//! `roemer check` ([`RunFile::suggestions`]) and by nothing else; no run changes.
//!
//! A value is suggested only if a measurement compares it with the default, if the run is of the kind that was measured (the same system and kind of
//! object, with a spacing, a distance of the edge and a time within the measured range or at most twice beyond it), and if the file does not set the key
//! itself. What the value did worse is said beside it. The other options of the table that the run can use and its file does not set are only named
//! ([`RunFile::options_without_advice`]), which says nothing of what was measured. What a warning says already ([`super::known_limits`], [`super::coarse_holes`]) is not said again.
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
        let (last, others) = links.split_last().expect("every suggestion has a source");
        let others = if others.is_empty() { String::new() } else { format!("{} and ", others.join(", ")) };
        format!("{} Measured in {others}{last}", self.reason)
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
    reason: "It lets the rate of change that the outer edge takes from the interior fall off faster, and the edge disturbs a hole at rest less: with the edge at 48 masses the lapse at the \
             horizon, which should be 0.376, was off by 5.40e-5 with it and by 1.15e-2 with the default, on average over the times from 300 to 400 masses. At 26 and 51 masses, in shorter runs, \
             the horizon's mass gained almost nothing. The run with the edge at 48 began from a stationary trumpet and not from a puncture.",
    sources: &["verification/outer-edge/README.md", "verification/outer-distance/PLAN.md", "verification/outer-distance/results/rule_long-hole.json"],
};

const EDGE_NEAR: Suggestion = Suggestion {
    reason: "It lets the rate of change that the outer edge takes from the interior fall off faster, and the edge disturbs a hole at rest less: with the edge at 12 masses the irreducible mass \
             changed by up to 0.0433 % with it and by up to 0.551 % with the default. It was measured with one spacing only, 8 cells per mass, up to a time of 2.2 times the distance of the edge. \
             With the edge at 26 masses and farther the horizon's mass gained almost nothing.",
    sources: &["verification/outer-distance/README.md", "verification/outer-distance/PLAN.md", "verification/outer-distance/results/rule_long-hole.json"],
    ..EDGE_LONG
};

const COUPLING_MC: Suggestion = Suggestion {
    table: "fluid",
    key: "coupling",
    value: "\"fourth_order\"",
    reason: "It carries the metric to the fluid and the fluid's energy and momentum back to fourth order, and a star at rest keeps its central density better: with \"mc\" and the outer edge \
             \"sommerfeld\" at 21 it was off by -0.99 % with it and by -9.4 % with the default coupling at a finest spacing of 0.75, and by +0.50 and -2.0 % at 0.375, on average over the second \
             half of a run to t_end = 50. The violation of the momentum constraint was up to 43 % larger with it. A step took 1.11 times as long on a processor and, with \"wenoz\", 1.38 times on \
             a graphics card, more than the 1.25 times we had allowed.",
    sources: &["verification/star-balance/fourth-order-metric/0.16/RESULTS.md", "verification/star-balance/fourth-order-metric/PLAN_0.18.md"],
};

const COUPLING_WENOZ: Suggestion = Suggestion {
    reason: "It carries the metric to the fluid and the fluid's energy and momentum back to fourth order, and a star at rest keeps its central density better: with \"wenoz\" and the default \
             outer edge at 21 to 22 it was off by -1.8 % with it and by -10.6 % with the default coupling at a finest spacing of 0.75, and by -0.66 and -4.9 % at 0.5, on average over the times \
             from 25 to 48. With the edge \"sommerfeld\" its error did not fall on finer grids: +0.40, +0.63 and +0.83 % at 0.75, 0.5 and 0.375. The violation of the Hamiltonian constraint at \
             the end was larger with it, 5.95e-4 against 4.51e-4 at 0.75, and a step took 1.38 times as long on a graphics card, more than the 1.25 times we had allowed.",
    sources: &["verification/outer-edge/results/star_fourth_order.txt", "verification/outer-edge/results/star.txt", "verification/star-balance/fourth-order-metric/0.16/RESULTS.md", "verification/star-balance/fourth-order-metric/PLAN_0.18.md"],
    ..COUPLING_MC
};

const COUPLING_FIELD: Suggestion = Suggestion {
    reason: "It carries the metric to the fluid and the fluid's energy and momentum back to fourth order, and a star at rest with a field of at most 3e-5 keeps its central density better: with \
             \"wenoz\" and the default outer edge at 24 it fell by 0.62 % with it and by 5.4 % with the default coupling up to t_end = 100, at a finest spacing of 0.5. The violation of the \
             Hamiltonian constraint at the end was larger with it, 1.67e-4 against 0.96e-4. A step of a star without a field took 1.38 times as long on a graphics card, more than the 1.25 times \
             we had allowed.",
    sources: &["verification/star-balance/fourth-order-metric/PLAN_0.18.md"],
    ..COUPLING_MC
};

const WEAK_INSIDE: Suggestion = Suggestion {
    table: "evolution",
    key: "dissipation_weight",
    value: "\"sqrt_chi\"",
    reason: "It weakens the dissipation inside a hole, and a spinning hole at rest with few cells moves less by itself: with 8 cells of the finest spacing per mass by 0.004 with it and by 0.18 \
             without it within a time of 100, and with 10 cells and dissipation = 0.5 by 0.014 with it and by 0.22 without it. With 16 cells the violation of the Hamiltonian constraint near the \
             hole was up to 3.6 % larger with it. Only one spin and one gauge were measured, the effect on gravitational waves was not, and a hole with 4 cells still started to move.",
    sources: &["verification/dissipation-weight/README.md"],
};

/// One option: a value to try that is not the default, and what is known about it for a run that can use it.
struct Rule {
    table: &'static str,
    key: &'static str,
    /// (for trial runs; the tests put it into every run file that the option is named for)
    #[cfg_attr(not(test), allow(dead_code))]
    trial: &'static str,
    /// The run can use the option.
    usable: fn(&RunFile) -> bool,
    advice: fn(&RunFile, &Body) -> Option<&'static Suggestion>,
}

const RULES: &[Rule] = &[
    Rule { table: "boundary", key: "fall_off", trial: "3.0", usable: has_the_default_edge, advice: |_, b| fall_off(b) },
    Rule { table: "fluid", key: "coupling", trial: "\"fourth_order\"", usable: fluid_on_boxes, advice: coupling },
    Rule { table: "evolution", key: "dissipation_weight", trial: "\"sqrt_chi\"", usable: |rf| evolved(rf) && rf.evolution.dissipation > 0.0, advice: dissipation_weight },
    // (the shift of a universe is zero)
    Rule { table: "evolution", key: "dissipation_shift_weight", trial: "2.6666666666666665", usable: |rf| evolved(rf) && rf.cosmology.is_none(), advice: none },
    Rule { table: "evolution", key: "impose_algebraic_constraints", trial: "true", usable: evolved, advice: none },
    Rule { table: "evolution", key: "ricci_gamma", trial: "\"from_metric\"", usable: |rf| evolved(rf) && rf.gauge.params.formulation == Formulation::Z4c, advice: none },
    Rule {
        table: "evolution.damping",
        key: "divide_by_lapse",
        trial: "true",
        usable: |rf| evolved(rf) && rf.gauge.params.formulation.has_damping() && rf.gauge.params.damping.kappa1 > 0.0,
        advice: none,
    },
    Rule { table: "evolution", key: "join_order", trial: "6", usable: |rf| evolved(rf) && rf.grid.levels > 1 && !rf.initial_data.is_star(), advice: none },
];

/// No value of the option was measured to be better in any kind of run file: the plan tells what was tried.
fn none(_: &RunFile, _: &Body) -> Option<&'static Suggestion> {
    None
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
    /// One puncture at rest at the middle of the grid, in a run with the settings of the measurements; its spin is in units of its bare mass squared.
    Hole { spin: f64, near: Surroundings },
    /// One polytrope with Γ = 2 like the measured ones, in equilibrium and at rest at the middle of the grid, with the settings of the measurements.
    Star(Surroundings),
    Other,
}

/// Lengths and times are in units of the mass.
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

/// K ρ_c of the star with which the coupling was measured (K = 100, ρ_c = 1.28e-3). Twice of it is below the heaviest star's.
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
        let star = |k: f64, gamma: f64, rho_c: f64, position: [f64; 3]| {
            if gamma == 2.0 && off(position) <= g.spacing && within(k * rho_c, STAR / 2.0, STAR * 2.0) {
                Self::Star(near(crate::hydro::fluid3d::Tov::solve(k, gamma, rho_c).mass))
            } else {
                Self::Other
            }
        };
        if !usual_numerics(rf) {
            return Self::Other;
        }
        match &rf.initial_data {
            // (a hole with momentum is another problem; measured 0.02 to 0.06 of the mass off the middle)
            InitialDataSpec::Punctures(p, _) if p.len() == 1 && p[0].momentum == [0.0; 3] && off(p[0].position) <= 0.125 * p[0].mass => Self::Hole { spin: p[0].spin.iter().map(|s| s * s).sum::<f64>().sqrt() / p[0].mass.powi(2), near: near(p[0].mass) },
            InitialDataSpec::Tov { k, gamma, rho_c, pressure_factor, velocity, eos: None, .. } if *pressure_factor == 1.0 && *velocity == 0.0 => star(*k, *gamma, *rho_c, [0.0; 3]),
            InitialDataSpec::Stars { gamma, stars, eos: None, .. } if stars.len() == 1 && stars[0].velocity == [0.0; 3] => star(stars[0].k, *gamma, stars[0].rho_c, stars[0].position),
            _ => Self::Other,
        }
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

/// For a hole without spin. With a spin, for a pair and for a star at rest no gain was shown.
fn fall_off(body: &Body) -> Option<&'static Suggestion> {
    let Body::Hole { spin: 0.0, near: n } = body else { return None };
    // edge 48, cells of 0.047, errors from t = 300 to 400
    if within(n.edge, 40.0, 60.0) && within(n.spacing, 0.0234, 0.094) && within(n.t_end, 300.0, 800.0) {
        return Some(&EDGE_LONG);
    }
    // edge 6 and 12, cells of 0.125, to 2.2 times the edge
    (n.edge_is_felt && within(n.edge, 3.0, 12.0) && within(n.spacing, 0.0625, 0.25) && n.t_end <= 4.4 * n.edge).then_some(&EDGE_NEAR)
}

fn coupling(rf: &RunFile, body: &Body) -> Option<&'static Suggestion> {
    let Body::Star(n) = body else { return None };
    // (a star of mass 1.400)
    let (h, t, edge) = (n.spacing * 1.4, n.t_end * 1.4, n.edge * 1.4);
    let like = |finest: f64, longest: f64, nearest: f64| within(h, finest, 1.0) && within(t, 25.0, longest) && edge >= nearest * (1.0 - ROUNDING);
    // (the gain shrinks with the spacing, so nothing is said of finer grids than the measured ones; the density was averaged over times from 25 on)
    match (rf.evolution.fluid_scheme.reconstruction, &rf.evolution.mhd) {
        (Reconstruction::WenoZ, Some(m)) => (like(0.5, 200.0, 24.0) && m.field.b_max.is_some_and(|b| b <= 3e-5)).then_some(&COUPLING_FIELD),
        (Reconstruction::WenoZ, None) => like(0.375, 100.0, 21.0).then_some(&COUPLING_WENOZ),
        // (with the default edge it was not run)
        (Reconstruction::Mc, None) => (like(0.375, 100.0, 21.0) && rf.evolution.radpower().is_none()).then_some(&COUPLING_MC),
        _ => None,
    }
}

fn dissipation_weight(rf: &RunFile, body: &Body) -> Option<&'static Suggestion> {
    let Body::Hole { spin, near: n } = body else { return None };
    let (cells, sigma) = (1.0 / n.spacing, rf.evolution.dissipation);
    // 8 cells with 0.1, 6.4 and 10 cells with 0.5
    let most = if sigma > super::coarse_holes::DISSIPATION { 10.0 } else { 9.9 };
    // the measured spin was 0.55
    (within(*spin, 0.3, 0.8) && within(cells, 6.4, most) && sigma >= 0.05 && within(n.t_end, 20.0, 200.0)).then_some(&WEAK_INSIDE)
}

/// Of every rule whose option the run can use and its file does not set, what it advises.
fn findings(rf: &RunFile) -> Vec<(&'static Rule, Option<&'static Suggestion>)> {
    let body = Body::of(rf);
    RULES.iter().filter(|r| (r.usable)(rf) && !rf.given.0.contains(&format!("{}.{}", r.table, r.key))).map(|r| (r, (r.advice)(rf, &body))).collect()
}

pub(crate) fn suggestions(rf: &RunFile) -> Vec<Suggestion> {
    findings(rf).into_iter().filter_map(|(_, s)| s.copied()).collect()
}

pub(crate) fn without_advice(rf: &RunFile) -> Vec<String> {
    findings(rf).into_iter().filter(|(_, s)| s.is_none()).map(|(r, _)| format!("[{}] {}", r.table, r.key)).collect()
}

/// The part "Suggestions" of `roemer check`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn lines(rf: &RunFile) -> Vec<String> {
    let found = rf.suggestions();
    let mut said = Vec::new();
    if found.is_empty() {
        said.push("no suggestions for this run".to_string());
    } else {
        said.push("suggestions, each from a measurement of ours (the run stays as it is unless you write the line into its file):".to_string());
        for s in &found {
            said.push(format!("  {}", s.setting()));
            said.push(format!("    {}", s.said()));
        }
    }
    let open = rf.options_without_advice();
    if !open.is_empty() {
        said.push(format!("  roemer check has no advice on {} for this run; what these options do and what was measured: https://numericalsolution.com/docs/numerical-options.html", open.join(", ")));
    }
    said
}

#[cfg(test)]
mod tests;
