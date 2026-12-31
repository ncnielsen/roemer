//! The refined fluid branch of [`super::run_with`]: stars (`kind = "tov"`, `"lorene"` or `"fuka"` with `[grid]
//! levels > 1`, or `kind = "stars"`) evolved with the cell-centred fluid on every box of the refinement tree ([`FluidTree`]), coupled
//! to Z4c or on the fixed spacetime (`[evolution] cowling = true`). The boxes are those of [`super::layout`]: nested
//! boxes about `[grid] centre`, moved toward a star with `follow`, or one chain per star with `[grid.chains]`; the
//! stars are tracked by their centres of rest mass ([`FluidTree::centre_of_mass`]) and the boxes follow them after
//! every coarse step, merging when they meet. Observers: `constraints`, `adm`, `fluid` (t, ρ at the grid centre,
//! ρ_max, rest mass, α at the centre), `horizon` (about `centre`, default the grid centre, until it finds a horizon, then about
//! the centroid of the last one found, the excision with it; with the rest mass outside it; every `fast_every` instead of `every` once the lapse there is below `fast_below_lapse`,
//! [`horizon_cadence`]), `track` (each star's centre), `fields` (every box; the fluid averaged to the points), `waves`
//! (Ψ₄'s modes on spheres about the grid centre, as for vacuum runs) and `tracers`
//! ([`crate::hydro::tracers`]: integrated on the processor from the state at their steps; on the GPU the state is
//! copied back at those steps, see [`crate::hydro::tracers::TracerObserver::is_step`]).
//! Imported data (`kind = "lorene"` or `"fuka"`) are tracked from the centres of `[[initial_data.star_centre]]`.
//! Checkpoints hold the layout, every box's spacetime and time history, every box's conserved and primitive
//! variables, the stars' positions and the output, so that a resumed run is computationally equivalent (identical to
//! the last bit) to an uninterrupted one.

use super::*;
use crate::run::registry::{InitialData, Prepared};
use std::sync::Mutex;
use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::Tov;
use crate::hydro::fluid_tree::stars::{superposed, MovingStar, TrackedStar};
use crate::hydro::fluid_tree::FluidTree;

/// The imported data of a `kind = "lorene"` or `"fuka"` run, read once: the parsed keys, the
/// data and the fluid's equation of state ([`crate::initial_data::lorene::LoreneData::load`]: LORENE's polytrope as a Γ-law gas,
/// or the run file's for FUKA's, checked against the data). Dereferences to the data.
pub(crate) struct Imported {
    pub spec: crate::run::runfile::LoreneSpec,
    pub data: crate::initial_data::lorene::LoreneData,
    pub eos: Eos,
}

impl std::ops::Deref for Imported {
    type Target = crate::initial_data::lorene::LoreneData;
    fn deref(&self) -> &Self::Target {
        &self.data
    }
}

/// Data that an extension gives point by point, prepared for the run.
pub(crate) struct Asked {
    data: Prepared,
    eos: Eos,
    rho_atm: f64,
    positions: Vec<[f64; 3]>,
}

impl Asked {
    /// The fluid at `x`; `failed` keeps the error of the first place, by its coordinates, that has one.
    fn primitives(&self, x: [f64; 3], failed: &Mutex<Option<([f64; 3], crate::Error)>>) -> [f64; 5] {
        match self.data.at(x, &mut []) {
            Ok(p) => [p.density, p.velocity[0], p.velocity[1], p.velocity[2], p.pressure],
            Err(e) => {
                let mut first = failed.lock().unwrap();
                if first.as_ref().is_none_or(|(y, _)| x < *y) {
                    *first = Some((x, e));
                }
                [0.0; 5]
            }
        }
    }

    /// The stars as the run follows them. A star reaches as far from its centre as the density along one of the axes stays above 10⁻³ of the central
    /// one, looked at in steps of `h`, but not farther than half the way to the next star.
    fn tracked(&self, h: f64, half_width: f64) -> crate::Result<Vec<TrackedStar>> {
        let density = |x: [f64; 3]| self.data.at(x, &mut []).map(|p| p.density).map_err(|e| e.prefixed(format!("x = {x:?}")));
        let apart = |a: &[f64; 3], b: &[f64; 3]| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt();
        let star = |(i, &position): (usize, &[f64; 3])| {
            let rho_c = density(position)?;
            if rho_c <= self.rho_atm {
                return Err(format!("star {} at {position:?}: the density there, {rho_c:e}, is not above the atmosphere's", i + 1).into());
            }
            let next = self.positions.iter().enumerate().filter(|(j, _)| *j != i).map(|(_, p)| 0.5 * apart(p, &position)).fold(half_width, f64::min);
            let mut radius = h;
            for axis in 0..6 {
                let mut r = h;
                while r < next && {
                    let mut x = position;
                    x[axis / 2] += if axis % 2 == 0 { r } else { -r };
                    density(x)? > 1e-3 * rho_c
                } {
                    r += h;
                }
                radius = radius.max(r.min(next));
            }
            Ok(TrackedStar { position, radius, rho_c })
        };
        self.positions.iter().enumerate().map(star).collect()
    }
}

/// Stars that are not made from the TOV equations here.
pub(crate) enum Given {
    Imported(Imported),
    Asked(Asked),
}

impl Given {
    pub fn imported(&self) -> Option<&Imported> {
        match self {
            Self::Imported(i) => Some(i),
            Self::Asked(_) => None,
        }
    }
    /// An extension's data, for its observers.
    pub fn data(&self) -> Option<&dyn InitialData> {
        match self {
            Self::Imported(_) => None,
            Self::Asked(a) => Some(a.data.data.as_ref()),
        }
    }
}

/// The imported data of `rf` ([`Imported`]) or an extension's; None for other kinds.
pub(crate) fn given(rf: &RunFile, reg: &Registry) -> crate::Result<Option<Given>> {
    if let InitialDataSpec::Fluid(f) = &rf.initial_data {
        let data = reg.prepared(rf)?.ok_or("an extension's data without a build function")?;
        let eos = rf.initial_data.fluid_eos().expect("a star");
        return Ok(Some(Given::Asked(Asked { data, eos, rho_atm: f.rho_atm, positions: f.positions.clone() })));
    }
    match rf.initial_data.imported() {
        Some(spec) => {
            let (data, eos) = crate::initial_data::lorene::LoreneData::load(&spec)?;
            Ok(Some(Given::Imported(Imported { spec, data, eos })))
        }
        None => Ok(None),
    }
}

/// The fluid's equation of state, the atmosphere's density, the stars of `rf` and, for `kind = "tov"`, its pressure
/// factor and radial velocity. Of data that are `given`: their equation of state, no TOV stars.
pub(crate) fn stars_of(rf: &RunFile, given: Option<&Given>) -> Result<(Eos, f64, Vec<MovingStar>, f64, f64), String> {
    match given {
        Some(Given::Imported(i)) => return Ok((i.eos, i.spec.rho_atm, Vec::new(), 1.0, 0.0)),
        Some(Given::Asked(a)) => return Ok((a.eos, a.rho_atm, Vec::new(), 1.0, 0.0)),
        None => {}
    }
    let eos = rf.initial_data.fluid_eos().expect("a star");
    Ok(match &rf.initial_data {
        InitialDataSpec::Tov { k, rho_c, rho_atm, pressure_factor, velocity, .. } => {
            (eos, *rho_atm, vec![MovingStar { tov: Tov::solve_eos(&eos, *k, *rho_c), position: [0.0; 3], velocity: [0.0; 3] }], *pressure_factor, *velocity)
        }
        InitialDataSpec::Stars { rho_atm, stars, .. } => (
            eos,
            *rho_atm,
            stars.iter().map(|s| MovingStar { tov: Tov::solve_eos(&eos, s.k, s.rho_c), position: s.position, velocity: s.velocity }).collect(),
            1.0,
            0.0,
        ),
        _ => unreachable!("a refined fluid run needs kind = \"tov\", \"stars\" or \"lorene\""),
    })
}

/// Checks of a refined fluid run that need the stars: each inside level 0 with a margin, none touching another.
/// Imported LORENE data on refined levels: the boxes are laid out before the values are evaluated at their points,
/// so boxes that follow the stars (`[grid.follow]`, `[grid.chains]`) and the `track` observer need the stars' centres in the
/// run file (`[[initial_data.star_centre]]`, checked against the data when they are read); adaptive refinement is
/// not available (its boxes depend on the data); the half-width is checked when the data are read.
pub(crate) fn check_stars(rf: &RunFile) -> Result<(), String> {
    if let Some(spec) = rf.initial_data.imported() {
        let (kind, cmd) = (spec.kind(), spec.centres_command());
        if rf.grid.adaptive.is_some() {
            return Err(format!("[grid.adaptive]: adaptive refinement is not available with kind = \"{kind}\": its boxes would need values where none were evaluated; use fixed boxes or boxes that follow the stars ([grid.chains], [grid] follow)"));
        }
        if spec.star_centres.is_empty() {
            if rf.grid.follow.is_some() || rf.grid.chains_from.is_some() {
                return Err(format!("[grid.follow] and [grid.chains] with kind = \"{kind}\" need the stars' centres to lay out the boxes: add two [[initial_data.star_centre]] entries ({cmd} prints them)"));
            }
            if let Some(i) = rf.observe.iter().position(|o| o.kind == "track") {
                return Err(format!("[[observe {}]] track with kind = \"{kind}\" needs the stars' centres: add two [[initial_data.star_centre]] entries ({cmd} prints them)", i + 1));
            }
        }
        return Ok(());
    }
    let hw = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
    if let InitialDataSpec::Fluid(f) = &rf.initial_data {
        let off = |p: &[f64; 3]| (0..3).map(|a| (p[a] - rf.grid.centre[a]).abs()).fold(0.0f64, f64::max);
        if let Some((i, p)) = f.positions.iter().enumerate().find(|(_, p)| off(p) >= hw) {
            return Err(format!("star {} at {p:?} does not lie in level 0 (half-width {hw:.2})", i + 1));
        }
        if f.positions.is_empty() && let Some(i) = rf.observe.iter().position(|o| o.kind == "track") {
            return Err(format!("[[observe {}]] track: the initial data {} say no positions of stars", i + 1, f.kind));
        }
        return Ok(());
    }
    if !rf.initial_data.eos_is_here() {
        return Ok(());
    }
    let (_, _, stars, _, _) = stars_of(rf, None)?;
    for (i, s) in stars.iter().enumerate() {
        let r = s.tov.radius_isotropic;
        let off = (0..3).map(|a| (s.position[a] - rf.grid.centre[a]).abs()).fold(0.0f64, f64::max);
        if off + 1.2 * r > hw {
            return Err(format!("star {} (isotropic radius {r:.2} at {:?}) does not fit level 0 (half-width {hw:.2}) with a margin of 0.2 radii", i + 1, s.position));
        }
        for (j, o) in stars.iter().enumerate().skip(i + 1) {
            let d = (0..3).map(|a| (s.position[a] - o.position[a]).powi(2)).sum::<f64>().sqrt();
            if d <= r + o.tov.radius_isotropic {
                return Err(format!("stars {} and {} overlap (centres {d:.2} apart, radii {r:.2} and {:.2})", i + 1, j + 1, o.tov.radius_isotropic));
            }
        }
    }
    Ok(())
}

/// The memory of a refined fluid run per point of its boxes, in doubles: the spacetime's (as for vacuum runs) and
/// the fluid's (conserved and primitive variables, metric of the cells, Runge–Kutta states and rates, face fluxes
/// and flux registers).
pub(super) const FLUID_DOUBLES_PER_CELL: f64 = 10.0 + 54.0 + 25.0 + 15.0 + 30.0;

/// The GPU memory of the failure ring ([`crate::hydro::failure::FAILURE_RING_STEPS`] copies of every finest box's spacetime,
/// 22 fields per point unless Cowling, and its conserved variables, 5 per cell), in doubles, for
/// finest boxes of `n` points each (`boxes` of them). It is switched on when a horizon exists; a copy the card has no
/// memory for switches it off with a line in the log (review 1.1).
pub(super) fn gpu_ring_doubles(cowling: bool, n: usize, boxes: usize) -> f64 {
    let space = if cowling { 0.0 } else { crate::spacetime::z4c::Z4C_FIELDS as f64 * (n * n * n) as f64 };
    crate::hydro::failure::FAILURE_RING_STEPS as f64 * boxes as f64 * (space + 5.0 * ((n - 1) * (n - 1) * (n - 1)) as f64)
}

/// The magnetic field's memory per point of the boxes on the processor, in doubles: the state
/// [A | Φ̃] (4), its Runge–Kutta states and rates (about 4 × 4), the points' metric (11), the face and cell fields
/// (6). (On the GPU: `residency::fluid_box`.)
pub(super) const MHD_DOUBLES_PER_POINT: f64 = 4.0 + 16.0 + 11.0 + 6.0;

/// Build the tree of `rf` with the stars' spacetime and fluid.
pub(super) fn build_fluid_tree(rf: &RunFile) -> crate::Result<FluidTree> {
    build_fluid_tree_with(rf, given(rf, Registry::builtin())?.as_ref())
}

/// [`build_fluid_tree`] with the data that are not made here already read ([`given`]). LORENE data: the spacetime at every
/// box's points and the fluid's primitives at every box's cell centres, both evaluated by LORENE (`roemer
/// lorene-points` writes both for refined runs), no interpolation.
/// With `[fluid.magnetic]` the tree of [`build_hydro_tree`] with the magnetic field ([`crate::hydro::mhd`]).
pub(crate) fn build_fluid_tree_with(rf: &RunFile, given: Option<&Given>) -> crate::Result<FluidTree> {
    let Some(spec) = rf.evolution.mhd else { return build_hydro_tree(rf, given) };
    // the magnetic field (roadmap 0.10): A_φ = A_b ϖ² max(P − P_cut, 0)^n_s about each star's centre (the nearest
    // one), P the pressure at the edge, P_cut a fraction of the star's central pressure; with b_max or e_mag the
    // amplitude follows from a first build with A_b = 1 (B is linear in A_b, E_mag quadratic)
    let (_, _, stars, _, _) = stars_of(rf, given)?;
    let centres: Vec<[f64; 3]> = match given {
        Some(Given::Imported(i)) => {
            if i.spec.star_centres.is_empty() {
                return Err(format!("[fluid.magnetic] with kind = \"{}\" needs the stars' centres (two [[initial_data.star_centre]] entries; {} prints them): the field is laid out about them", i.spec.kind(), i.spec.centres_command()).into());
            }
            i.spec.star_centres.clone()
        }
        Some(Given::Asked(a)) if a.positions.is_empty() => return Err("[fluid.magnetic]: the initial data say no positions of stars, about which the field is laid out".into()),
        Some(Given::Asked(a)) => a.positions.clone(),
        None => stars.iter().map(|s| s.position).collect(),
    };
    let dt0 = rf.evolution.courant * rf.grid.spacing;
    // IllinoisGRMHD's limits ([`crate::hydro::mhd::MhdParams`]): the cold curve of a Γ-law is the polytrope of the initial
    // data (K of the star, the first star's for `stars`); LORENE's Γ-law data carry none (the pressure limits off)
    let k_cold = match &rf.initial_data {
        InitialDataSpec::Tov { k, eos: None, .. } => *k,
        InitialDataSpec::Stars { stars, eos: None, .. } => stars.first().map_or(0.0, |s| s.k),
        _ => 0.0,
    };
    let params = crate::hydro::mhd::MhdParams {
        xi: spec.xi.unwrap_or(1.5 / dt0),
        w_max: if spec.w_max > 0.0 { spec.w_max } else { f64::INFINITY },
        p_limits: spec.p_limits,
        k_cold,
        outer: spec.outer,
    };
    let field = spec.field;
    let magnetise = |ft: &mut FluidTree, a_b: f64| -> Result<(), String> {
        let pc: Vec<f64> = centres
            .iter()
            .map(|c| {
                let (l, i) = ft.finest_at(*c);
                let f = &ft.fluids[l][i];
                f.cell_at(*c).map_or(0.0, |q| f.q[q][4])
            })
            .collect();
        let pot = |x: [f64; 3], p: f64| {
            let mut best = (f64::INFINITY, 0usize);
            for (k, c) in centres.iter().enumerate() {
                let d = (0..3).map(|a| (x[a] - c[a]).powi(2)).sum::<f64>();
                if d < best.0 {
                    best = (d, k);
                }
            }
            let k = best.1;
            let (ax, ay) = crate::hydro::mhd::star_potential(x, centres[k], p, field.p_cut * pc[k], field.n_s, a_b);
            [ax, ay, 0.0]
        };
        ft.enable_mhd(params, pot)
    };
    let a_b = match (field.a_b, field.b_max, field.e_mag) {
        (Some(a), _, _) => a,
        (None, Some(b), _) => {
            let mut trial = build_hydro_tree(rf, given)?;
            magnetise(&mut trial, 1.0)?;
            let bmax = trial.magnetic_diagnostics().3;
            if bmax <= 0.0 {
                return Err("[fluid] b_max: the field of A_b = 1 vanishes (no pressure above P_cut on the grid)".into());
            }
            b / bmax
        }
        (None, None, Some(e)) => {
            // E_mag ∝ A_b² (B linear in A_b, the fluid's primitives unchanged by the field)
            let mut trial = build_hydro_tree(rf, given)?;
            magnetise(&mut trial, 1.0)?;
            let e1 = trial.magnetic_diagnostics().0;
            if e1 <= 0.0 {
                return Err("[fluid] e_mag: the field of A_b = 1 vanishes (no pressure above P_cut on the grid)".into());
            }
            (e / e1).sqrt()
        }
        (None, None, None) => 0.0,
    };
    let mut ft = build_hydro_tree(rf, given)?;
    magnetise(&mut ft, a_b)?;
    Ok(ft)
}

/// The masses of the stars of `rf`, set up for it ([`crate::run::runner::initial_masses`]).
pub(super) fn masses(rf: &RunFile, reg: &Registry) -> crate::Result<Vec<crate::run::masses::Mass>> {
    let given = given(rf, reg)?;
    let (_, _, stars, _, _) = stars_of(rf, given.as_ref())?;
    Ok(masses_of(&build_fluid_tree_with(rf, given.as_ref())?, given.as_ref(), &stars))
}

/// The masses of the stars of a filled tree.
pub(crate) fn masses_of(ft: &FluidTree, given: Option<&Given>, stars: &[MovingStar]) -> Vec<crate::run::masses::Mass> {
    match given {
        Some(Given::Imported(d)) => vec![crate::run::masses::imported(d, ft.rest_mass())],
        Some(Given::Asked(_)) => vec![crate::run::masses::asked(ft.rest_mass())],
        None => crate::run::masses::stars(stars, ft),
    }
}

/// The tree of [`build_fluid_tree_with`] without the field.
fn build_hydro_tree(rf: &RunFile, given: Option<&Given>) -> crate::Result<FluidTree> {
    let (eos, rho_atm, stars, pressure_factor, velocity) = stars_of(rf, given)?;
    // (the boxes of a fluid carry no other matter, and the stars' places are known: nothing is asked of the registry)
    let mut r = layout(rf)?;
    if let Some(Given::Asked(asked)) = given {
        let kind = rf.initial_data.registered().map_or("", |(k, _)| k);
        let named = |e: crate::Error| e.prefixed(format!("[initial_data] {kind}"));
        asked.data.fill(&mut r, rf).map_err(named)?;
        let failed = Mutex::new(None);
        let tree = FluidTree::new(r, rf.evolution.fluid_options(eos, rho_atm), |x| asked.primitives(x, &failed), rf.gauge.params, rf.evolution.dissipation, rf.evolution.cowling);
        return match failed.into_inner().unwrap() {
            Some((x, e)) => Err(named(e.prefixed(format!("x = {x:?}")))),
            None => tree,
        };
    }
    if let Some(Given::Imported(imported)) = given {
        let (spec, d) = (&imported.spec, &imported.data);
        let hw = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
        let off = rf.grid.centre.iter().fold(0.0f64, |m, c| m.max(c.abs()));
        if hw - off < d.half_width_needed() {
            return Err(format!("[grid] level 0 (half-width {hw:.2} about {:?}) does not hold the two stars with a margin: use a half-width of at least {:.2} about the origin", rf.grid.centre, d.half_width_needed()).into());
        }
        tracked_stars(rf, given, &[])?;
        let lapse = if rf.gauge.pre_collapsed_lapse { crate::initial_data::punctures::InitialLapse::PreCollapsed } else { crate::initial_data::punctures::InitialLapse::One };
        for node in r.levels.iter_mut().flatten() {
            fill_lorene(&mut node.grid, node.origin, d, spec, lapse)?;
            d.check_covers(crate::initial_data::lorene::cell_centres(node.grid.n() - 1, node.grid.h(), node.origin))
                .map_err(|e| format!("{e} (the cell centres of a refined fluid run: write the points again with this version's roemer {}-points)", spec.kind()))?;
        }
        return FluidTree::new(r, rf.evolution.fluid_options(eos, rho_atm), |x| d.primitive(x), rf.gauge.params, rf.evolution.dissipation, rf.evolution.cowling);
    }
    r.fill_from_adm(|x| superposed(&stars, x).0);
    let radius = stars[0].tov.radius_isotropic;
    let prim = |x: [f64; 3]| {
        let mut q = superposed(&stars, x).1;
        // `kind = "tov"`: a pressure perturbation and a radial velocity a·r/R, as on one level
        if pressure_factor != 1.0 {
            q[4] *= pressure_factor;
        }
        if velocity != 0.0 && q[0] > rho_atm {
            let rb = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            if rb < radius {
                for d in 0..3 {
                    q[1 + d] = velocity * x[d] / radius;
                }
            }
        }
        q
    };
    FluidTree::new(r, rf.evolution.fluid_options(eos, rho_atm), prim, rf.gauge.params, rf.evolution.dissipation, rf.evolution.cowling)
}

/// The stars the run tracks: the TOV stars of `kind = "tov"` and `"stars"`; for imported data the centres of the
/// run file (none when not given), checked against the data set to a cell of the finest level.
pub(crate) fn tracked_stars(rf: &RunFile, given: Option<&Given>, stars: &[MovingStar]) -> crate::Result<Vec<TrackedStar>> {
    let finest = rf.grid.spacing / (1u64 << (rf.grid.levels - 1)) as f64;
    match given {
        Some(Given::Imported(i)) => Ok(i.data.stars_at(&i.spec.star_centres, finest).map_err(|e| format!("{}: {e}", i.spec.file))?),
        Some(Given::Asked(a)) => a.tracked(finest, (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing),
        None => Ok(stars.iter().map(|s| s.tracked()).collect()),
    }
}

/// The `horizon` observer's faster cadence in a collapse: (`fast_below_lapse`, default 0.3, 0 turns it off;
/// `fast_every`, default a quarter of `every`, not below the coarse step `dt`). Once the lapse at the observer's
/// centre has fallen below the first, the horizon is searched every `fast_every`.
pub(crate) fn horizon_cadence(o: &ObserveSpec, dt: f64) -> (f64, f64) {
    (o.number_or_default("fast_below_lapse"), key_f64(o, "fast_every", 0.25 * o.every).max(dt))
}

pub(super) fn run_refined_fluid(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> crate::Result<()> {
    crate::run::systems::fluid_tree::run(rf, name, out_dir, attrs, opts, &mut log)
}

#[cfg(test)]
mod emag_diagnosis;
#[cfg(test)]
mod magnetised_star;
#[cfg(test)]
mod tests;

/// The positions the boxes follow: the stars' tracked centres, the one nearest to the horizon's centroid replaced by
/// it once a horizon exists (`horizon`; review 1.12: after a collapse the centre of rest mass is that of the debris).
pub(crate) fn follow_targets(tracked: &[[f64; 3]], horizon: Option<[f64; 3]>) -> Vec<[f64; 3]> {
    let mut v = tracked.to_vec();
    if let Some(c) = horizon {
        let d = |p: &[f64; 3]| (0..3).map(|a| (p[a] - c[a]).powi(2)).sum::<f64>();
        if let Some(near) = (0..v.len()).min_by(|&a, &b| d(&v[a]).total_cmp(&d(&v[b]))) {
            v[near] = c;
        }
    }
    v
}

/// The series of the rest-mass budget ([`crate::hydro::fluid_budget`]), and at the end the attribute with its summary.
pub(crate) const FLUID_INTERVENTIONS: &str = "fluid_interventions";

/// The output attribute with each observer's horizon centre ("x y z; x y z; …", one per observer, `{:?}` so that a
/// resumed run reads back the same bits).
pub(crate) const HORIZON_CENTRES: &str = "horizon_centres";

/// The output attribute with the excised region's radius, the largest horizon radius found so far (`{:?}`, for
/// people; the checkpoints have a section for it).
pub(crate) const EXCISION_RADIUS: &str = "excision_radius";

/// The centres of [`HORIZON_CENTRES`], if there are `n` of three numbers each.
#[cfg(test)]
pub(crate) fn parse_centres(v: &str, n: usize) -> Option<Vec<[f64; 3]>> {
    let c: Vec<[f64; 3]> = v
        .split(';')
        .map(|p| {
            let x: Vec<f64> = p.split_whitespace().filter_map(|w| w.parse().ok()).collect();
            (x.len() == 3).then(|| [x[0], x[1], x[2]])
        })
        .collect::<Option<_>>()?;
    (c.len() == n).then_some(c)
}

/// Where the state is first not finite (for the message of a stopped run): the box, the spacetime's point and
/// field (with the lapse there) or the fluid's cell, its position and radius from the origin.
pub(crate) fn first_non_finite_at(ft: &FluidTree) -> (String, Option<(usize, usize)>) {
    for (l, level) in ft.tree.levels.iter().enumerate() {
        for (i, nd) in level.iter().enumerate() {
            let raw = nd.grid.raw();
            let n = nd.grid.n();
            let stride = raw.len() / (n * n * n);
            if let Some(k) = raw.iter().position(|v| !v.is_finite()) {
                let (p, f) = (k / stride, k % stride);
                let c = [p / (n * n), (p / n) % n, p % n];
                let x: [f64; 3] = std::array::from_fn(|a| nd.origin[a] + (c[a] as f64 - 0.5 * (n - 1) as f64) * nd.grid.h());
                let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
                let bad = raw.chunks_exact(stride).filter(|v| v.iter().any(|w| !w.is_finite())).count();
                let alpha = raw[p * stride + crate::spacetime::z4c::Z_ALPHA];
                return (format!("spacetime of box ({l}, {i}), field {f} at ({:.3}, {:.3}, {:.3}), r = {r:.3}, lapse {alpha:.4}; {bad} points not finite in that box", x[0], x[1], x[2]), Some((l, i)));
            }
        }
    }
    for (l, level) in ft.fluids.iter().enumerate() {
        for (i, f) in level.iter().enumerate() {
            if let Some(p) = f.u.iter().position(|v| v.iter().any(|w| !w.is_finite())) {
                let x = f.centre_of(p);
                let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
                let bad = f.u.iter().filter(|v| v.iter().any(|w| !w.is_finite())).count();
                return (format!("fluid of box ({l}, {i}) at ({:.3}, {:.3}, {:.3}), r = {r:.3}, lapse {:.4}, sqrt(gamma) {:.4}; {bad} cells not finite in that box", x[0], x[1], x[2], f.lapse(p), f.sqrt_gamma(p)), Some((l, i)));
            }
        }
    }
    ("nowhere (finite again)".into(), None)
}
