//! What a run says of the horizons it reports: a surface read on too coarse a grid, one on which the expansion does not vanish, or one that
//! has shrunk.
//! Its row stays in the output as it was found. The log says each once per observer, and the output has an attribute per observer
//! (`<series>_too_coarse`, `<series>_large_expansion`, `<series>_shrinks`) with the rule, how many rows it is true for, and the worst of them ([`Marks`]).
//! What can be known beforehand, `roemer check` says ([`expected`]).

use super::observer::ObserveCx;
use super::runfile::{InitialDataSpec, RunFile};
use crate::analysis::horizon::{Horizon, LARGE_EXPANSION, MIN_CELLS};

/// The grid a surface was read from.
pub(crate) struct ReadFrom {
    /// The level's number and the finest one's, from 1 as in run files.
    pub level: usize,
    pub finest: usize,
    pub spacing: f64,
}

/// The rows of one observer that one rule is true for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Marks {
    pub rows: usize,
    pub first: f64,
    pub last: f64,
    pub worst: f64,
    pub worst_at: f64,
}

impl Marks {
    /// `marks` and the row at time `t` with `value`; `worse`: whether the first value is worse than the second.
    fn with(marks: Option<Self>, t: f64, value: f64, worse: fn(f64, f64) -> bool) -> Self {
        let mut m = marks.unwrap_or(Self { rows: 0, first: t, last: t, worst: value, worst_at: t });
        (m.rows, m.last) = (m.rows + 1, t);
        if worse(value, m.worst) {
            (m.worst, m.worst_at) = (value, t);
        }
        m
    }

    /// The text of the attribute, after `rule`; [`Self::parse`] reads it back exactly.
    fn text(&self, rule: &str) -> String {
        format!("{rule}; rows: {}; first at t = {:?}; last at t = {:?}; worst {:?} at t = {:?}", self.rows, self.first, self.last, self.worst, self.worst_at)
    }

    pub(crate) fn parse(text: &str) -> Option<Self> {
        let mut p = text.rsplit("; ");
        let (worst, worst_at) = p.next()?.strip_prefix("worst ")?.split_once(" at t = ")?;
        let last = p.next()?.strip_prefix("last at t = ")?;
        let first = p.next()?.strip_prefix("first at t = ")?;
        let rows = p.next()?.strip_prefix("rows: ")?;
        Some(Self { rows: rows.parse().ok()?, first: first.parse().ok()?, last: last.parse().ok()?, worst: worst.parse().ok()?, worst_at: worst_at.parse().ok()? })
    }
}

/// Add the row to the attribute `name` of the output; whether it is the attribute's first.
pub(crate) fn mark(cx: &mut ObserveCx, name: &str, rule: &str, value: f64, worse: fn(f64, f64) -> bool) -> bool {
    // (a resumed run goes on with the record of its checkpoint's output)
    let before = cx.out.attr(name).and_then(Marks::parse);
    cx.out.set_attr(name, &Marks::with(before, cx.t, value, worse).text(rule));
    before.is_none()
}

/// A horizon whose irreducible mass is below this part of the largest that its observer reported before has shrunk. The area of a black
/// hole does not fall in general relativity, whatever the matter that the program evolves. The hole that this rule was made for lost 0.7 %
/// by t = 74, 3 % by 98, and was gone by 270; the same hole on the same grid with Z4c lost 0.2 % by the grid's errors in 350 M.
pub(crate) const SHRUNK: f64 = 0.99;

/// Look at the surface `h` that observer `cx.index` is about to report, in general relativity.
pub(crate) fn look_at(cx: &mut ObserveCx, h: &Horizon, from: &ReadFrom) {
    look_at_surface(cx, h, from);
    // (a surface with a mark of its own says nothing about the hole's area)
    if h.cells(from.spacing) < MIN_CELLS || h.keeps_expansion() {
        return;
    }
    let (series, mass) = (cx.series, h.irreducible_mass);
    let Some((largest, at)) = largest_before(cx, from.spacing) else { return };
    if mass < SHRUNK * largest && mark(cx, &format!("{series}_shrinks"), &format!("irreducible mass below {SHRUNK} of the largest before"), mass / largest, |a, b| a < b) {
        cx.shared.notes.push(format!(
            "warning: observer {series}: the horizon has shrunk: its irreducible mass is {mass:.4}, {:.1} % less than the {largest:.4} at t = {at}. A black hole's area does not fall, so do not rely on this hole any more: use a finer grid, and Z4c if the run has another formulation. Only the horizon of one hole of a pair may shrink, after the two have merged. The output's attribute {series}_shrinks counts such rows",
            100.0 * (1.0 - mass / largest)
        ));
    }
}

/// The largest irreducible mass in the observer's rows and its time, of surfaces with [`MIN_CELLS`] cells of `spacing` to their radius on
/// which the expansion vanishes.
fn largest_before(cx: &ObserveCx, spacing: f64) -> Option<(f64, f64)> {
    let s = cx.out.series(cx.series)?;
    let column = |name: &str| s.columns.iter().position(|c| c == name);
    // (generalized harmonic runs write the mass under its full name)
    let (mass, radius, residual) = (column("M_irr").or(column("irreducible_mass"))?, column("mean_radius")?, column("residual"));
    s.rows
        .iter()
        .filter(|r| r[mass] > 0.0 && r[radius] >= MIN_CELLS * spacing && residual.is_none_or(|c| 2.0 * r[mass] * r[c] <= LARGE_EXPANSION))
        .map(|r| (r[mass], r[0]))
        .reduce(|a, b| if b.0 > a.0 { b } else { a })
}

/// Look at how well the surface `h` is resolved. Alone where a horizon may shrink: in scalar-Gauss-Bonnet gravity.
pub(crate) fn look_at_surface(cx: &mut ObserveCx, h: &Horizon, from: &ReadFrom) {
    let series = cx.series;
    let ReadFrom { level, finest, spacing } = *from;
    let cells = h.cells(spacing);
    if cells < MIN_CELLS && mark(cx, &format!("{series}_too_coarse"), &format!("mean radius below {MIN_CELLS} cells of the level read"), cells, |a, b| a < b) {
        let remedy = if level < finest { format!("Leave out its key level, so that the finest ({finest}) is taken, or give a finer one") } else { "Give the hole a finer grid".into() };
        cx.shared.notes.push(format!(
            "warning: observer {series}: the horizon's mean radius ({:.3}) is only {cells:.1} cells of level {level} (spacing {spacing}): its mass can be wrong by some per cent. At least {MIN_CELLS} cells are needed. {remedy}. The output's attribute {series}_too_coarse counts such rows",
            h.mean_radius
        ));
    }
    let left = h.scaled_expansion();
    if h.keeps_expansion() && mark(cx, &format!("{series}_large_expansion"), &format!("largest expansion times 2 M_irr above {LARGE_EXPANSION}"), left, |a, b| a > b) {
        cx.shared.notes.push(format!(
            "warning: observer {series}: the surface reported as a horizon keeps an expansion of {:.2e}, times its areal radius 2 M_irr {left:.2}; on a resolved horizon that is below {LARGE_EXPANSION}. Do not rely on its mass and spin: the grid is too coarse ({cells:.1} cells to its mean radius), or the surface is too far from round for its l_max, or it is no horizon. The output's attribute {series}_large_expansion counts such rows",
            h.max_expansion
        ));
    }
}

/// A horizon's mean radius per mass in the usual (moving-puncture) gauge, once it has settled: an estimate.
const RADIUS_PER_MASS: f64 = 0.8;

/// The `horizon` observers whose key `level` will leave their hole too few cells.
pub(crate) fn expected(rf: &RunFile) -> Vec<String> {
    let masses: Vec<f64> = match &rf.initial_data {
        InitialDataSpec::Punctures(ps, _) => ps.iter().map(|p| p.mass).collect(),
        InitialDataSpec::Xcts(x) => x.black_holes.iter().map(|p| p.mass).collect(),
        _ => return Vec::new(),
    };
    let mut found = Vec::new();
    for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "horizon") {
        let Some(level) = o.integer("level").filter(|l| (1..=rf.grid.levels).contains(l)) else { continue };
        let (mass, whose) = match o.body() {
            Some(k) if (1..=masses.len()).contains(&k) => (masses[k - 1], format!("puncture {k}, mass {}", masses[k - 1])),
            _ if masses.len() > 1 => (masses.iter().sum(), format!("the common horizon, total mass {}", masses.iter().sum::<f64>())),
            _ => (masses.iter().sum(), format!("mass {}", masses.iter().sum::<f64>())),
        };
        let spacing = rf.grid.spacing / (1u64 << (level - 1)) as f64;
        let cells = RADIUS_PER_MASS * mass / spacing;
        if cells < MIN_CELLS * (1.0 - 1e-9) {
            let remedy = if level < rf.grid.levels { format!("Leave out level, so that the finest ({}) is taken, or give a finer one", rf.grid.levels) } else { "Give the hole a finer grid".into() };
            found.push(format!(
                "warning: [[observe {}]] horizon: level = {level} has spacing {spacing}, about {cells:.1} cells to the horizon's radius ({whose}; an estimate, with a radius of {RADIUS_PER_MASS} of the mass). With fewer than {MIN_CELLS} its mass can be wrong by some per cent. {remedy}",
                i + 1
            ));
        }
    }
    found
}

/// The finest box about a hole should reach at least this many horizon radii from it: the horizon grows in coordinate radius as the
/// gauge settles, and the finder starts outside it.
pub(crate) const BOX_PER_RADIUS: f64 = 2.0;

/// The `horizon` observers whose box, the one of their key `level` or else the finest about the hole, may not hold the horizon.
pub(crate) fn small_boxes(rf: &RunFile) -> Vec<String> {
    let g = &rf.grid;
    let fuka = crate::initial_data::fuka_hole::HoleSpec::of(rf);
    // each hole's place, the radius its horizon is expected to reach, and where that is from
    let settled = |m: f64| (RADIUS_PER_MASS * m, format!("about {:.3}, an estimate: {RADIUS_PER_MASS} of the mass", RADIUS_PER_MASS * m));
    let holes: Vec<([f64; 3], (f64, String))> = match (&rf.initial_data, &fuka) {
        (InitialDataSpec::Punctures(ps, _), _) => ps.iter().map(|p| (p.position, settled(p.mass))).collect(),
        (InitialDataSpec::Xcts(x), _) => x.black_holes.iter().map(|p| (p.position, settled(p.mass))).collect(),
        (_, Some(h)) => vec![([0.0; 3], h.mass.map(settled).filter(|s| s.0 > h.horizon_radius).unwrap_or((h.horizon_radius, format!("{} at the start", h.horizon_radius))))],
        _ => return Vec::new(),
    };
    // (adaptive boxes are laid out as the run goes)
    if g.adaptive.is_some() || rf.evolution.cowling {
        return Vec::new();
    }
    let mut found = Vec::new();
    for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "horizon") {
        // (the box about several holes together forms as they merge)
        let hole = match o.body() {
            Some(k) if (1..=holes.len()).contains(&k) => &holes[k - 1],
            _ if holes.len() == 1 => &holes[0],
            _ => continue,
        };
        let (p, (radius, whence)) = hole;
        let given = o.integer("level").filter(|l| (1..=g.levels).contains(l));
        let Some((level, half)) = crate::run::coarse_holes::finest_box(g, *p, given.unwrap_or(g.levels)) else { continue };
        // a box that follows the hole has it in the middle; within a cell of the middle a hole counts as there
        let moves = g.follow.is_some() || g.chains_from.is_some_and(|c| level >= c);
        let off = if moves { 0.0 } else { (0..3).map(|a| (p[a] - g.centre[a]).abs()).fold(0.0f64, f64::max) };
        let off = (off - g.spacing / (1u64 << level) as f64).max(0.0);
        if half - off < BOX_PER_RADIUS * radius * (1.0 - 1e-9) {
            found.push(format!(
                "warning: [[observe {}]] horizon: the box of level {} reaches {:.4} from the hole, less than {BOX_PER_RADIUS} times the horizon's radius ({whence}). The horizon may grow out of it, and is then not found: make the box larger, or give a coarser level",
                i + 1,
                level + 1,
                half - off
            ));
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_marks_read_back_from_their_text() {
        let mut m = None;
        for (t, v) in [(0.1, 4.5), (0.30000000000000004, 2.7), (0.7, 3.0)] {
            m = Some(Marks::with(m, t, v, |a, b| a < b));
        }
        let m = m.unwrap();
        assert_eq!(m, Marks { rows: 3, first: 0.1, last: 0.7, worst: 2.7, worst_at: 0.30000000000000004 });
        assert_eq!(Marks::parse(&m.text("a rule; with a semicolon")), Some(m));
        assert_eq!(Marks::parse("something else"), None);
    }

    /// The rows of the hole of spin 0.84 that CCZ4 lost and Z4c kept (28 December 2026): the first is said once, at 0.98 of its largest
    /// mass, the second never; rows without a horizon, on too few cells or with a large expansion do not count.
    #[test]
    fn a_horizon_that_shrinks_is_said_once() {
        use crate::run::{observer::Shared, output::RunOutput, system::SystemView};
        let lost = [(0.0, 0.8783), (49.2, 0.8887), (73.7, 0.8823), (98.3, 0.8624), (150.5, 0.7492), (199.7, 0.5812)];
        let kept = [(0.0, 0.8783), (49.2, 0.8873), (98.3, 0.8871), (199.7, 0.8867), (270.3, 0.8863), (399.4, 0.8859)];
        for (rows, said) in [(lost, [0, 0, 0, 1, 1, 1]), (kept, [0; 6])] {
            let (mut out, mut shared) = (RunOutput::default(), Shared::default());
            out.declare("horizon", &["t", "M_irr", "mean_radius", "residual"]);
            out.push("horizon", &[-3.0, f64::NAN, f64::NAN, f64::NAN]);
            out.push("horizon", &[-2.0, 2.0, 0.1, 1e-3]);
            out.push("horizon", &[-1.0, 2.0, 0.5, 1e-1]);
            for ((t, mass), said) in rows.into_iter().zip(said) {
                let mut cx = ObserveCx { view: SystemView::Ext(&()), t, s: 0, dt: 0.1, out: &mut out, shared: &mut shared, from: 0.0, series: "horizon", index: 0 };
                let h = Horizon { centre: [0.0; 3], l_max: 0, coefficients: vec![], area: 0.0, irreducible_mass: mass, mean_radius: 0.5, max_expansion: 3e-3, iterations: 0 };
                look_at(&mut cx, &h, &ReadFrom { level: 9, finest: 9, spacing: 0.024 });
                out.push("horizon", &[t, mass, 0.5, 3e-3]);
                assert_eq!(shared.notes.len(), said, "t = {t}: {:?}", shared.notes);
            }
            let marks = out.attr("horizon_shrinks").and_then(Marks::parse);
            assert_eq!(marks.map(|m| (m.rows, m.first, m.last)), (said[5] == 1).then_some((3, 98.3, 199.7)));
            println!("{:?}", shared.notes);
        }
    }
}
