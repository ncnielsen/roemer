//! Observers whose row follows from the boxes alone: they keep nothing from one output to the next.

use super::holes::Unused;
use super::{names, Start};
use crate::analysis::psi4::psi4_on;
use crate::analysis::sampler::{Place, Sampler};
use crate::analysis::sphere::SphereQuadrature;
use crate::analysis::waveforms;
use crate::hydro::fluid_budget;
use crate::run::observer::{ObserveCx, StepObserver};
use crate::run::runfile::ObserveSpec;
use crate::run::runner::reach::{about_a_star, adm_radius, psi4_radius};
use crate::run::runner::refined_fluid::FLUID_INTERVENTIONS;
use crate::run::runner::{key_f64, key_usize};
use crate::run::system::{Restore, SystemKind};
use crate::run::wave_marks;
use crate::spacetime::z4c_grid::{Z4cBoundary, PSI4_MARGIN};

/// The row of one output, without its time.
pub(super) type Row = fn(&ObserveSpec, &mut ObserveCx) -> Vec<f64>;

struct Rows {
    spec: ObserveSpec,
    row: Row,
    kept: Unused,
}

pub(super) fn boxed(o: &ObserveSpec, s: &Start, row: Row) -> Box<dyn StepObserver> {
    Box::new(Rows { spec: o.clone(), row, kept: Unused::of(s) })
}

impl StepObserver for Rows {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let mut row = vec![cx.t];
        row.extend((self.row)(&self.spec, cx));
        Ok(Some(row))
    }
    fn save(&self) -> Vec<f64> {
        self.kept.save()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.kept.restore(v)
    }
}

/// The level of the key `level`, from 0; the finest where none is given.
pub(super) fn level_of(o: &ObserveSpec, boxes: &Sampler) -> usize {
    key_usize(o, "level", boxes.levels()).clamp(1, boxes.levels()) - 1
}

/// The shell of `constraints`: about the middle of the first box of its level, or, for stars whose boxes stand still, about the grid's
/// centre ([`about_a_star`]).
pub(super) fn constraints_of(s: &Start) -> Row {
    match s.system == SystemKind::FluidTree && !about_a_star(s.rf) {
        true => |o, cx| {
            let boxes = cx.view.boxes();
            shell(o, boxes.at(level_of(o, &boxes), boxes.centre), boxes.centre)
        },
        false => |o, cx| {
            let boxes = cx.view.boxes();
            let first = &boxes.level(level_of(o, &boxes))[0];
            shell(o, first, first.origin)
        },
    }
}

/// The norms of the constraints on box `b` in the shell about `centre`, with the fluid's E and S_i as the source (the constraints of vacuum would
/// report the matter itself inside a star).
fn shell(o: &ObserveSpec, b: &Place, centre: [f64; 3]) -> Vec<f64> {
    let source = b.source();
    if source.is_none() && b.grid.boundary() == Z4cBoundary::Periodic {
        // (every point, across the faces: a periodic box has no middle and no edge)
        let c = b.grid.periodic_constraints();
        return vec![c.hamiltonian_l2, c.momentum_l2];
    }
    let c = b.grid.constraints_in_shell_with(b.local(centre), o.number_or_default("r_in"), key_f64(o, "r_out", 0.8 * b.half_width()), source.as_deref());
    vec![c.hamiltonian_rms, c.momentum_rms]
}

pub(super) fn adm_columns(s: &Start) -> Vec<String> {
    let mut c = names(&["t", "M_ADM", "J_z"]);
    c.extend(s.boxes.far_metric.map(|_| "M_ADM_f".to_string()));
    c
}

pub(super) fn adm(o: &ObserveSpec, cx: &mut ObserveCx) -> Vec<f64> {
    let boxes = cx.view.boxes();
    let b = &boxes.level(0)[0];
    let (r, rings) = (adm_radius(o, b.half_width(), b.grid.h()), wave_marks::adm_rings(cx, o));
    let mut row = vec![b.grid.adm_mass(r, rings), b.grid.adm_angular_momentum_z(r, rings)];
    // (a run resumed from a checkpoint written before this column existed goes on without it)
    if let Some(far) = boxes.far_metric.filter(|_| cx.out.series(cx.series).is_some_and(|s| s.columns.len() == 4)) {
        row.push(b.grid.adm_mass_far(r, rings, &far));
    }
    row
}

/// The extraction radii of a `waves` observer: `radii`, else [`psi4_radius`] of the coarsest level.
fn wave_radii(o: &ObserveSpec, boxes: &Sampler) -> Vec<f64> {
    let b = &boxes.level(0)[0];
    match o.keys.get("radii").and_then(|v| v.as_array()) {
        Some(a) => a.iter().map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).expect("radii: numbers, checked when the run file was read")).collect(),
        None => vec![psi4_radius(b.half_width(), b.grid.h())],
    }
}

/// The columns of a `waves` observer: t, then the real and imaginary parts of Ψ₄'s modes (l, m) up to `l_max` at
/// each radius.
pub(crate) fn waves_columns(o: &ObserveSpec, boxes: &Sampler) -> Vec<String> {
    let modes = waveforms::mode_list(o.integer_or_default("l_max") as i64);
    let of = |r: f64| modes.iter().flat_map(move |(l, m)| ["re", "im"].map(|p| format!("r{r}_l{l}m{m}_{p}")));
    std::iter::once("t".to_string()).chain(wave_radii(o, boxes).into_iter().flat_map(of)).collect()
}

/// Each sphere on the finest level whose first box holds it, centred like level 0, with the margin of Ψ₄ and of the interpolation. Ψ₄ is
/// taken from the vacuum Weyl tensor: for stars the spheres lie outside the matter (the atmosphere's contribution is negligible).
pub(super) fn waves(o: &ObserveSpec, cx: &mut ObserveCx) -> Vec<f64> {
    let boxes = &cx.view.boxes();
    let l_max = o.integer_or_default("l_max");
    let rings = o.integer("n_theta").unwrap_or_else(|| waveforms::default_rings(l_max));
    wave_marks::keep(cx, rings);
    let (mut row, mut carried) = (Vec::new(), Vec::new());
    // (the spheres were checked against the coarsest level)
    let level = |r: f64| boxes.finest_with_sphere(r, PSI4_MARGIN).unwrap_or(0);
    // (a box computes once what neighbouring spheres share)
    for radii in wave_radii(o, boxes).chunk_by(|a, b| level(*a) == level(*b)) {
        let spheres: Vec<_> = radii.iter().map(|r| SphereQuadrature::new(*r, rings)).collect();
        for (sphere, psi4) in spheres.iter().zip(psi4_on(boxes.level(level(radii[0]))[0].grid, &spheres)) {
            let modes = waveforms::modes(sphere, &psi4, l_max as i64);
            carried.push(wave_marks::carried(sphere, &psi4, &modes));
            row.extend(modes.iter().flatten());
        }
    }
    let per = row.len() / carried.len();
    wave_marks::look_at(cx, &carried, rings, l_max, |r, k| r[1 + k * per..][..per].iter().map(|v| v * v).sum::<f64>().sqrt());
    row
}

pub(super) fn track_columns(n: usize) -> Vec<String> {
    std::iter::once("t".to_string()).chain((1..=n).flat_map(|i| ["x", "y", "z"].map(|a| format!("{a}{i}")))).collect()
}

pub(super) fn track(_: &ObserveSpec, cx: &mut ObserveCx) -> Vec<f64> {
    cx.shared.tracked.iter().flatten().copied().collect()
}

pub(super) fn magnetic(_: &ObserveSpec, cx: &mut ObserveCx) -> Vec<f64> {
    let (energy, div_max, div_l2, b_max) = cx.view.boxes().stars().magnetic_diagnostics();
    vec![energy, div_max, div_l2, b_max]
}

pub(super) fn fluid(_: &ObserveSpec, cx: &mut ObserveCx) -> Vec<f64> {
    let boxes = cx.view.boxes();
    let (stars, c) = (boxes.stars(), boxes.centre);
    vec![stars.density_at(c), stars.max_density(), stars.rest_mass(), stars.lapse_at(c)]
}

/// [`fluid`], and the row of the rest-mass budget since the last output.
pub(super) fn fluid_and_budget(o: &ObserveSpec, cx: &mut ObserveCx) -> Vec<f64> {
    let row = fluid(o, cx);
    let (m, now) = (row[2], cx.view.budget().unwrap_or_default());
    let (last, m_last) = cx.shared.budget_rows.get_or_insert_with(Default::default);
    cx.out.push(FLUID_INTERVENTIONS, &fluid_budget::row(cx.t, m, m_last.unwrap_or(m), &fluid_budget::interval(&now, last)));
    (*last, *m_last) = (now, Some(m));
    row
}
