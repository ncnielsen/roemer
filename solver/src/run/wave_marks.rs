//! What a run says of the spheres on which it reads waves (observers `waves`, `psi4` and `cce_worldtube`) and the integrals of `adm`: too few
//! rings given, said before the run ([`expected`]), and (for `waves` and `psi4`) a large part of Ψ₄ in orders the modes leave out, said while it runs ([`look_at`]):
//! once in the log, and in the attribute `<series>_short_waves` of the output, which counts the rows
//! ([`super::horizon_marks::Marks`]).
//!
//! A quadrature of n rings (and 2n points on each) takes a mode of order l′ for one of order l when l + l′ is above 2n − 1.
//! With 12 rings that is every order from 20 on for l = 4; a wave of five cells' length on a sphere of radius 40 cells reaches order 50.

use super::horizon_marks::mark;
use super::observer::ObserveCx;
use super::runfile::{ObserveSpec, RunFile};
use crate::analysis::sphere::SphereQuadrature;
use crate::analysis::waveforms::RINGS;

/// The warning is given when the orders left out have more than this part (rms over a sphere) of the largest Ψ₄ so far.
pub(crate) const LARGE_REST: f64 = 0.5;

/// The rings of the spheres of observer `cx.index`: those given, else `default`; but a run started before that
/// default (rows in its output and no attribute `<series>_rings`) goes on with the `before` it began with, so that a series
/// is read in one way from its first row to its last. The attribute keeps the number.
pub(crate) fn rings(cx: &mut ObserveCx, given: Option<usize>, default: usize, before: usize) -> usize {
    let begun = cx.out.attr(&format!("{}_rings", cx.series)).and_then(|n| n.parse().ok());
    let n = given.or(begun).unwrap_or_else(|| {
        if cx.out.series(cx.series).is_some_and(|s| !s.rows.is_empty()) {
            before
        } else {
            default
        }
    });
    keep(cx, n);
    n
}

/// The rings of the sphere of an `adm` observer: [`RINGS`] where none are given (16 before 0.16). The integrands are smooth far
/// away, and a few rings hold them; the others are there for short waves, which J_z above all would otherwise take in.
pub(crate) fn adm_rings(cx: &mut ObserveCx, o: &ObserveSpec) -> usize {
    rings(cx, o.integer("n_theta"), RINGS, 16)
}

/// Keep the number of rings in the attribute `<series>_rings`; where rows were written before there was one, the log
/// says that few rings stay few.
pub(crate) fn keep(cx: &mut ObserveCx, rings: usize) {
    let name = format!("{}_rings", cx.series);
    if cx.out.attr(&name).is_some() {
        return;
    }
    cx.out.set_attr(&name, &rings.to_string());
    if rings < RINGS && cx.out.series(cx.series).is_some_and(|s| !s.rows.is_empty()) {
        let what = if cx.series.starts_with("adm") { "make J_z wrong" } else { "are partly taken for the modes" };
        cx.shared.notes.push(format!("warning: observer {}: this run was begun with {rings} rings on its spheres and goes on with them, so that its rows are read in one way. They are few: short waves in the fields {what}. A run started anew takes {RINGS}", cx.series));
    }
}

/// What one sphere of radius `radius` carried: the rms (times √4π) of all of Ψ₄, and of the part that the modes read do not hold.
pub(crate) struct Carried {
    pub radius: f64,
    whole: f64,
    rest: f64,
}

/// [`Carried`] of `psi4` on `sphere`, whose modes up to some l_max are `modes`.
pub(crate) fn carried(sphere: &SphereQuadrature, psi4: &[[f64; 2]], modes: &[[f64; 2]]) -> Carried {
    let square = |v: &[f64; 2]| v[0] * v[0] + v[1] * v[1];
    let whole: f64 = sphere.nodes.iter().zip(psi4).map(|(q, p)| q.weight * square(p)).sum();
    let held: f64 = modes.iter().map(square).sum();
    Carried { radius: sphere.radius, whole: whole.sqrt(), rest: (whole - held).max(0.0).sqrt() }
}

/// Look at the row observer `cx.index` is about to write. The rest of a sphere is compared with the largest Ψ₄ there so far, so that
/// a moment at which Ψ₄ passes through zero does not count: `held(row, k)` is the rms of the modes of sphere `k` in an earlier row.
pub(crate) fn look_at(cx: &mut ObserveCx, spheres: &[Carried], rings: usize, l_max: usize, held: impl Fn(&[f64], usize) -> f64) {
    let series = cx.series;
    let earlier = |k: usize| cx.out.series(series).map_or(0.0, |s| s.rows.iter().map(|r| held(r, k)).fold(0.0, f64::max));
    let parts = spheres.iter().enumerate().filter(|(_, c)| c.rest > LARGE_REST * c.whole).map(|(k, c)| (c.rest / c.whole.max(earlier(k)), c.radius));
    let (part, radius) = parts.fold((0.0, 0.0), |a, b| if b.0 > a.0 { b } else { a });
    if part <= LARGE_REST || !mark(cx, &format!("{series}_short_waves"), &format!("Psi4 in orders above l = {l_max} (rms) over {LARGE_REST} of the largest Psi4 so far"), part, |a, b| a > b) {
        return;
    }
    let so = if rings < RINGS {
        format!("With only {rings} rings such short waves are partly taken for the modes: give n_theta = {RINGS} or leave the key out")
    } else {
        "The modes are read apart from them, but the grid may be too coarse there, or l_max too small; the energy of the observer psi4 counts them".into()
    };
    cx.shared.notes.push(format!("warning: observer {series}: on the sphere of radius {radius} Psi4 in orders above l = {l_max} is {:.0} % (rms) of the largest Psi4 there so far. {so}. The output's attribute {series}_short_waves counts such rows", 100.0 * part));
}

/// The `waves`, `psi4`, `cce_worldtube` and `adm` observers with fewer rings given than [`RINGS`].
pub(crate) fn expected(rf: &RunFile) -> Vec<String> {
    let few = rf.observe.iter().enumerate().filter(|(_, o)| matches!(o.kind.as_str(), "waves" | "psi4" | "cce_worldtube" | "adm"));
    few.filter_map(|(i, o)| {
        let n = o.integer("n_theta").filter(|&n| n < RINGS)?;
        let what = if o.kind == "adm" {
            format!("short waves in the fields then make J_z wrong (in our tests its error with 16 rings was 30 to 1000 times that with {RINGS}; the mass hardly changed)")
        } else {
            format!("short waves in the fields are then taken for low modes (in our tests the modes were wrong by up to 14 % of the short waves with 12 rings, by less than 0.1 % with {RINGS})")
        };
        Some(format!("warning: [[observe {}]] {}: n_theta = {n} rings are few: {what}. Give n_theta = {RINGS} or leave the key out", i + 1, o.kind))
    })
    .collect()
}
