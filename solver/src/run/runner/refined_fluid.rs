//! The refined fluid branch of [`super::run_with`] (roadmap 5f): stars (`kind = "tov"` or `"lorene"` with `[grid]
//! levels > 1`, or `kind = "stars"`) evolved with the cell-centred fluid on every box of the refinement tree ([`FluidTree`]), coupled
//! to Z4c or on the fixed spacetime (`[evolution] cowling = true`). The boxes are those of [`super::layout`]: nested
//! boxes about `[grid] centre`, moved toward a star with `follow`, or one chain per star with `chains_from`; the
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
//! variables, the stars' positions and the output, so that a resumed run equals an uninterrupted one bit for bit.

use super::*;
use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::Tov;
use crate::hydro::fluid_cells::CellFluid;
use crate::hydro::fluid_tree::stars::{superposed, MovingStar, TrackedStar};
use crate::hydro::fluid_tree::FluidTree;

/// The imported data of a `kind = "lorene"` (roadmap 5g) or `"fuka"` (0.10) run, read once: the parsed keys, the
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

/// The imported data of `rf` ([`Imported`]); None for other kinds.
pub(crate) fn lorene_of(rf: &RunFile) -> Result<Option<Imported>, String> {
    match rf.initial_data.imported() {
        Some(spec) => {
            let (data, eos) = crate::initial_data::lorene::LoreneData::load(&spec)?;
            Ok(Some(Imported { spec, data, eos }))
        }
        None => Ok(None),
    }
}

/// The fluid's equation of state, the atmosphere's density, the stars of `rf` and, for `kind = "tov"`, its pressure
/// factor and radial velocity. Imported data (`lorene`, read by [`lorene_of`]): its equation of state, no TOV stars
/// (the data set holds them).
pub(crate) fn stars_of(rf: &RunFile, lorene: Option<&Imported>) -> Result<(Eos, f64, Vec<MovingStar>, f64, f64), String> {
    if let Some(i) = lorene {
        return Ok((i.eos, i.spec.rho_atm, Vec::new(), 1.0, 0.0));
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
/// so boxes that follow the stars (`follow`, `chains_from`) and the `track` observer need the stars' centres in the
/// run file (`[[initial_data.star_centre]]`, checked against the data when they are read); adaptive refinement is
/// not available (its boxes depend on the data); the half-width is checked when the data are read.
pub(crate) fn check_stars(rf: &RunFile) -> Result<(), String> {
    if let Some(spec) = rf.initial_data.imported() {
        let (kind, cmd) = (spec.kind(), spec.centres_command());
        if rf.grid.adaptive.is_some() {
            return Err(format!("[grid.adaptive]: adaptive refinement is not available with kind = \"{kind}\": its boxes would need values where none were evaluated; use fixed boxes or boxes that follow the stars (chains_from, follow)"));
        }
        if spec.star_centres.is_empty() {
            if rf.grid.follow.is_some() || rf.grid.chains_from.is_some() {
                return Err(format!("[grid] follow and chains_from with kind = \"{kind}\" need the stars' centres to lay out the boxes: add two [[initial_data.star_centre]] entries ({cmd} prints them)"));
            }
            if let Some(i) = rf.observe.iter().position(|o| o.kind == "track") {
                return Err(format!("[[observe {}]] track with kind = \"{kind}\" needs the stars' centres: add two [[initial_data.star_centre]] entries ({cmd} prints them)", i + 1));
            }
        }
        return Ok(());
    }
    let (_, _, stars, _, _) = stars_of(rf, None)?;
    let hw = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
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

/// The GPU memory of a refined fluid run (`numerical_relativity_gpu::GpuFluidTree`) in doubles: per point of its
/// boxes, and per point of the largest box (work arrays shared by all boxes). The spacetime (unless Cowling): the
/// Z4c fields with the fluid's 11 stress-energy fields (33) as the state, its right-hand side, two Runge–Kutta
/// states, the state before and after the step (boxes with children) and the parent's earlier state (refined
/// boxes): 7 × 33, and the NewRad weights. The fluid per cell: conserved and primitive variables (10), the
/// cells' metric (53), two Runge–Kutta states (10), the state before and after the step (10), two flux registers
/// (30), the covered and composite masks (two 4-byte integers: 1). Shared: the vertex quantities (46), the cells'
/// stress-energy (11), the face fluxes (15), the rates (5) and the budget's per-cell path and change of D (1.5).
pub(super) fn gpu_doubles(cowling: bool) -> (f64, f64) {
    let space = if cowling { 0.0 } else { 7.0 * 33.0 + 1.0 };
    (space + 10.0 + 53.0 + 10.0 + 10.0 + 30.0 + 1.0, 46.0 + 11.0 + 15.0 + 5.0 + 1.5)
}

/// The GPU memory of the failure ring ([`crate::hydro::failure::FAILURE_RING_STEPS`] copies of every finest box's spacetime
/// with its source fields, 33 per point unless Cowling, and its conserved variables, 5 per cell), in doubles, for
/// finest boxes of `n` points each (`boxes` of them). It is switched on when a horizon exists; a copy the card has no
/// memory for switches it off with a line in the log (review 1.1).
pub(super) fn gpu_ring_doubles(cowling: bool, n: usize, boxes: usize) -> f64 {
    let space = if cowling { 0.0 } else { 33.0 * (n * n * n) as f64 };
    crate::hydro::failure::FAILURE_RING_STEPS as f64 * boxes as f64 * (space + 5.0 * ((n - 1) * (n - 1) * (n - 1)) as f64)
}

/// The magnetic field's memory (roadmap 0.10) per point of the boxes, in doubles: on the processor the state
/// [A | Φ̃] (4), its Runge–Kutta states and rates (about 4 × 4), the points' metric (11), the face and cell fields
/// (6); on the GPU per point the state, two Runge–Kutta states, before and after the step (20) and the points'
/// metric (11), shared by all boxes the face and cell fields, face data, gauge scalar and rates (35).
pub(super) const MHD_DOUBLES_PER_POINT: f64 = 4.0 + 16.0 + 11.0 + 6.0;
pub(super) const MHD_GPU_DOUBLES: (f64, f64) = (31.0, 35.0);

/// Build the tree of `rf` with the stars' spacetime and fluid.
pub(super) fn build_fluid_tree(rf: &RunFile) -> Result<FluidTree, String> {
    build_fluid_tree_with(rf, lorene_of(rf)?.as_ref())
}

/// [`build_fluid_tree`] with the imported data already read ([`lorene_of`]). LORENE data: the spacetime at every
/// box's points and the fluid's primitives at every box's cell centres, both evaluated by LORENE (`roemer
/// lorene-points` writes both for refined runs), no interpolation.
/// With `[fluid] mhd = true` the tree of [`build_hydro_tree`] with the magnetic field (roadmap 0.10, [`crate::hydro::mhd`]).
pub(crate) fn build_fluid_tree_with(rf: &RunFile, lorene: Option<&Imported>) -> Result<FluidTree, String> {
    let Some(spec) = rf.evolution.mhd else { return build_hydro_tree(rf, lorene) };
    // the magnetic field (roadmap 0.10): A_φ = A_b ϖ² max(P − P_cut, 0)^n_s about each star's centre (the nearest
    // one), P the pressure at the edge, P_cut a fraction of the star's central pressure; with b_max or e_mag the
    // amplitude follows from a first build with A_b = 1 (B is linear in A_b, E_mag quadratic)
    let (_, _, stars, _, _) = stars_of(rf, lorene)?;
    let centres: Vec<[f64; 3]> = match lorene {
        Some(i) => {
            if i.spec.star_centres.is_empty() {
                return Err(format!("[fluid] mhd = true with kind = \"{}\" needs the stars' centres (two [[initial_data.star_centre]] entries; {} prints them): the field is laid out about them", i.spec.kind(), i.spec.centres_command()));
            }
            i.spec.star_centres.clone()
        }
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
        outer_extrapolate: spec.outer_extrapolate,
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
            let mut trial = build_hydro_tree(rf, lorene)?;
            magnetise(&mut trial, 1.0)?;
            let bmax = trial.magnetic_diagnostics().3;
            if bmax <= 0.0 {
                return Err("[fluid] b_max: the field of A_b = 1 vanishes (no pressure above P_cut on the grid)".into());
            }
            b / bmax
        }
        (None, None, Some(e)) => {
            // E_mag ∝ A_b² (B linear in A_b, the fluid's primitives unchanged by the field)
            let mut trial = build_hydro_tree(rf, lorene)?;
            magnetise(&mut trial, 1.0)?;
            let e1 = trial.magnetic_diagnostics().0;
            if e1 <= 0.0 {
                return Err("[fluid] e_mag: the field of A_b = 1 vanishes (no pressure above P_cut on the grid)".into());
            }
            (e / e1).sqrt()
        }
        (None, None, None) => 0.0,
    };
    let mut ft = build_hydro_tree(rf, lorene)?;
    magnetise(&mut ft, a_b)?;
    Ok(ft)
}

/// The tree of [`build_fluid_tree_with`] without the field.
fn build_hydro_tree(rf: &RunFile, lorene: Option<&Imported>) -> Result<FluidTree, String> {
    let (eos, rho_atm, stars, pressure_factor, velocity) = stars_of(rf, lorene)?;
    let mut r = layout(rf)?;
    if let Some(imported) = lorene {
        let (spec, d) = (&imported.spec, &imported.data);
        let hw = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
        let off = rf.grid.centre.iter().fold(0.0f64, |m, c| m.max(c.abs()));
        if hw - off < d.half_width_needed() {
            return Err(format!("[grid] level 0 (half-width {hw:.2} about {:?}) does not hold the two stars with a margin: use a half-width of at least {:.2} about the origin", rf.grid.centre, d.half_width_needed()));
        }
        tracked_stars(rf, lorene, &[])?;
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
pub(crate) fn tracked_stars(rf: &RunFile, lorene: Option<&Imported>, stars: &[MovingStar]) -> Result<Vec<TrackedStar>, String> {
    match lorene {
        Some(i) => {
            let finest = rf.grid.spacing / (1u64 << (rf.grid.levels - 1)) as f64;
            i.data.stars_at(&i.spec.star_centres, finest).map_err(|e| format!("{}: {e}", i.spec.file))
        }
        None => Ok(stars.iter().map(|s| s.tracked()).collect()),
    }
}

/// The `horizon` observer's faster cadence in a collapse: (`fast_below_lapse`, default 0.3, 0 turns it off;
/// `fast_every`, default a quarter of `every`, not below the coarse step `dt`). Once the lapse at the observer's
/// centre has fallen below the first, the horizon is searched every `fast_every`.
pub(crate) fn horizon_cadence(o: &ObserveSpec, dt: f64) -> (f64, f64) {
    (key_f64(o, "fast_below_lapse", 0.3), key_f64(o, "fast_every", 0.25 * o.every).max(dt))
}

/// The matter source of the constraints at the points of box (l, i): E = (τ + D)/√γ and S_i/√γ from the cells'
/// conserved variables averaged to the points.
pub(crate) fn point_source(f: &CellFluid) -> Vec<[f64; 5]> {
    f.at_points(&f.u)
}

pub(super) fn run_refined_fluid(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> crate::Result<()> {
    crate::run::systems::fluid_tree::run(rf, name, out_dir, attrs, opts, &mut log)
}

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

/// The output attribute with the budget's state at a checkpoint: the run's counters, those of the last row and the
/// last row's rest mass (`{bits}`, so that a resumed run reads back the same bits). Older checkpoints lack it: their
/// runs count from the resume.
pub(crate) const BUDGET_PENDING: &str = "fluid_budget_pending";

#[cfg(test)]
pub(crate) fn pending_text(cur: &crate::hydro::fluid_budget::FluidBudget, last: &crate::hydro::fluid_budget::FluidBudget, m_last: Option<f64>) -> String {
    format!("{} | {} | {}", cur.to_text(), last.to_text(), m_last.map_or("-".to_string(), |m| m.to_bits().to_string()))
}

pub(crate) fn parse_pending(v: &str) -> Option<(crate::hydro::fluid_budget::FluidBudget, crate::hydro::fluid_budget::FluidBudget, Option<f64>)> {
    let p: Vec<&str> = v.split('|').map(str::trim).collect();
    if p.len() != 3 {
        return None;
    }
    let m = match p[2] {
        "-" => None,
        b => Some(f64::from_bits(b.parse().ok()?)),
    };
    Some((crate::hydro::fluid_budget::FluidBudget::parse(p[0])?, crate::hydro::fluid_budget::FluidBudget::parse(p[1])?, m))
}

/// The output attribute with each observer's horizon centre ("x y z; x y z; …", one per observer, `{:?}` so that a
/// resumed run reads back the same bits).
pub(crate) const HORIZON_CENTRES: &str = "horizon_centres";

/// The output attribute with the excised region's radius, the largest horizon radius found so far (`{:?}`, so
/// that a resumed run reads back the same bits). Checkpoints written before 0.9 lack it: they resume from the
/// last radius found, as before.
pub(crate) const EXCISION_RADIUS: &str = "excision_radius";

/// The excised radius of a resumed run: the largest of `from_horizons` (the horizons last found) and the radius
/// kept in [`EXCISION_RADIUS`] (`kept`); `from_horizons` alone when no horizon has been found (or the excision is
/// off) or nothing readable was kept.
pub(crate) fn resumed_excision_radius(from_horizons: f64, kept: Option<&str>) -> f64 {
    match kept.and_then(|v| v.parse::<f64>().ok()) {
        Some(r) if from_horizons > 0.0 && r.is_finite() => from_horizons.max(r),
        _ => from_horizons,
    }
}

/// Where the state of `ft` is not finite, if anywhere: [`first_non_finite`]'s spacetime and conserved variables,
/// and also the parents' earlier states and the primitive variables (all of which a checkpoint holds).
pub(crate) fn non_finite_anywhere(ft: &FluidTree) -> Option<String> {
    let raw_ok = ft.tree.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite()));
    let u_ok = ft.fluids.iter().flatten().all(|f| f.u.iter().flatten().all(|v| v.is_finite()));
    if !raw_ok || !u_ok {
        return Some(first_non_finite(ft));
    }
    for (l, level) in ft.tree.levels.iter().enumerate() {
        for i in 0..level.len() {
            if ft.tree.older(l, i).is_some_and(|o| o.iter().any(|v| !v.is_finite())) {
                return Some(format!("the earlier state of box ({l}, {i})"));
            }
            if ft.fluids[l][i].q.iter().flatten().any(|v| !v.is_finite()) {
                return Some(format!("the primitive variables of box ({l}, {i})"));
            }
        }
    }
    None
}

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
pub(crate) fn first_non_finite(ft: &FluidTree) -> String {
    first_non_finite_at(ft).0
}

/// [`first_non_finite`] and the box it names.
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
