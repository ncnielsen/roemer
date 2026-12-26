//! Warnings about black holes (punctures) that may start to move by themselves: too few cells per mass, or more dissipation than was found
//! safe. Said by `roemer check` ([`RunFile::warnings`]) and in the log at the start of a run; never a refusal.
//!
//! The numbers are those of `verification/runaway-hole/` (branch diag/runaway-hole-0.15): spinning holes at rest, dissipation 0.1 unless said.

use super::runfile::{GridSpec, InitialDataSpec, RunFile};
use crate::spacetime::dissipation_weight::DissipationWeight;

/// Cells of the finest spacing around a puncture per mass parameter, at least.
pub const CELLS_PER_MASS: f64 = 10.0;
/// The largest dissipation without a weight that causes no warning.
pub const DISSIPATION: f64 = 0.1;

/// The finest of the first `levels` levels whose box holds `p` at the start (0 is the coarsest; on levels of chains there is a box
/// on each puncture), and the box's half-width.
pub(crate) fn finest_box(g: &GridSpec, p: [f64; 3], levels: usize) -> Option<(usize, f64)> {
    let off = (0..3).map(|a| (p[a] - g.centre[a]).abs()).fold(0.0f64, f64::max);
    (0..levels).rev().find_map(|l| {
        let chain = g.chains_from.is_some_and(|c| l >= c);
        let half = (if chain { g.chain_points } else { g.points_of_level(l) } - 1) as f64 / 2.0 * spacing(g, l);
        (chain || off < half).then_some((l, half))
    })
}

fn spacing(g: &GridSpec, level: usize) -> f64 {
    g.spacing / (1u64 << level) as f64
}

/// One line for all punctures with too few cells, one for the dissipation.
/// (No "t = " in them: that marks the lines of a run's progress in its log.)
pub(crate) fn warnings(rf: &RunFile) -> Vec<String> {
    // (a hole from FUKA sits at the origin; without the key `mass` its mass is not known here)
    let fuka = crate::initial_data::fuka_hole::HoleSpec::of(rf).and_then(|h| h.mass);
    let masses: Vec<f64> = match &rf.initial_data {
        InitialDataSpec::Punctures(ps, _) => ps.iter().map(|p| p.mass).collect(),
        InitialDataSpec::Xcts(x) => x.black_holes.iter().map(|p| p.mass).collect(),
        _ => fuka.into_iter().collect(),
    };
    let positions = if fuka.is_some() { vec![[0.0; 3]] } else { rf.initial_data.puncture_positions() };
    if masses.is_empty() || rf.evolution.cowling {
        return Vec::new();
    }
    let g = &rf.grid;
    let mut coarse = Vec::new();
    for (i, (p, m)) in positions.into_iter().zip(&masses).enumerate() {
        // (adaptive boxes are laid out as the run goes: at best the finest level holds the puncture)
        let level = if g.adaptive.is_some() { g.levels - 1 } else { finest_box(g, p, g.levels).map_or(0, |b| b.0) };
        let (h, at_most) = (spacing(g, level), if g.adaptive.is_some() { "at most " } else { "" });
        let cells = m / h;
        if cells < CELLS_PER_MASS * (1.0 - 1e-9) {
            coarse.push(format!("{} {} (mass {m}, finest spacing {h}): {at_most}{cells:.1}", if fuka.is_some() { "hole" } else { "puncture" }, i + 1));
        }
    }
    let mut found = Vec::new();
    if !coarse.is_empty() {
        found.push(format!(
            "warning: too few cells per mass: {}; use at least {CELLS_PER_MASS}. A black hole this coarse can start to move by itself: in our tests spinning holes at rest with 8 cells drifted by 0.18 within a time of 100, with 5.7 or fewer they ran away. Give it a finer grid, and look at its track",
            coarse.join(", ")
        ));
    }
    let sigma = rf.evolution.dissipation;
    if sigma > DISSIPATION && rf.gauge.params.dissipation_weight == DissipationWeight::One {
        found.push(format!(
            "warning: [evolution] dissipation = {sigma} with a black hole: more than {DISSIPATION} can make it move by itself. In our tests a spinning hole at rest with 10 cells per mass drifted by 0.22 within a time of 100 with 0.5. Leave it at {DISSIPATION}, and look at its track"
        ));
    }
    found
}
