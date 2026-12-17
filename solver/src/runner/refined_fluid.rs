//! The refined fluid branch of [`super::run_with`] (roadmap 5f): stars (`kind = "tov"` or `"lorene"` with `[grid]
//! levels > 1`, or `kind = "stars"`) evolved with the cell-centred fluid on every box of the refinement tree ([`FluidTree`]), coupled
//! to Z4c or on the fixed spacetime (`[evolution] cowling = true`). The boxes are those of [`super::layout`]: nested
//! boxes about `[grid] centre`, moved toward a star with `follow`, or one chain per star with `chains_from`; the
//! stars are tracked by their centres of rest mass ([`FluidTree::centre_of_mass`]) and the boxes follow them after
//! every coarse step, merging when they meet. Observers: `constraints`, `adm`, `fluid` (t, ρ at the grid centre,
//! ρ_max, rest mass, α at the centre), `horizon` (about `centre`, default the grid centre; with the rest mass
//! outside it), `track` (each star's centre), `fields` (every box; the fluid averaged to the points), `waves`
//! (Ψ₄'s modes on spheres about the grid centre, as for vacuum runs) and `tracers`
//! ([`crate::tracers`]: integrated on the processor from the state at their steps; on the GPU the state is
//! copied back at those steps, see [`crate::tracers::TracerObserver::is_step`]).
//! Imported LORENE data (`kind = "lorene"`) are tracked from the centres of `[[initial_data.star_centre]]`.
//! Checkpoints hold the layout, every box's spacetime and time history, every box's conserved and primitive
//! variables, the stars' positions and the output, so that a resumed run equals an uninterrupted one bit for bit.

use super::*;
use crate::eos::Eos;
use crate::fluid3d::Tov;
use crate::fluid_cells::CellFluid;
use crate::fluid_tree::stars::{superposed, MovingStar, TrackedStar};
use crate::fluid_tree::FluidTree;

const CK_TREE_FLUID_MAGIC: &[u8; 8] = b"NRCKFT01";

/// The imported data of a `kind = "lorene"` run (roadmap 5g), read once; None for other kinds.
fn lorene_of(rf: &RunFile) -> Result<Option<crate::lorene::LoreneData>, String> {
    match &rf.initial_data {
        InitialDataSpec::Lorene(spec) => Ok(Some(crate::lorene::LoreneData::read(Path::new(&spec.file))?)),
        _ => Ok(None),
    }
}

/// The fluid's equation of state, the atmosphere's density, the stars of `rf` and, for `kind = "tov"`, its pressure
/// factor and radial velocity. Imported LORENE data (`lorene`, read by [`lorene_of`]): the data set's polytrope as a
/// Γ-law gas, no TOV stars (the data set holds them).
fn stars_of(rf: &RunFile, lorene: Option<&crate::lorene::LoreneData>) -> Result<(Eos, f64, Vec<MovingStar>, f64, f64), String> {
    if let (InitialDataSpec::Lorene(spec), Some(d)) = (&rf.initial_data, lorene) {
        return Ok((d.eos()?, spec.rho_atm, Vec::new(), 1.0, 0.0));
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
pub(super) fn check_stars(rf: &RunFile) -> Result<(), String> {
    if let InitialDataSpec::Lorene(spec) = &rf.initial_data {
        if rf.grid.adaptive.is_some() {
            return Err("[grid] adaptive refinement is not available with kind = \"lorene\": its boxes would need values where none were evaluated; use fixed boxes or boxes that follow the stars (chains_from, follow)".into());
        }
        if spec.star_centres.is_empty() {
            if rf.grid.follow.is_some() || rf.grid.chains_from.is_some() {
                return Err("[grid] follow and chains_from with kind = \"lorene\" need the stars' centres to lay out the boxes: add two [[initial_data.star_centre]] entries (lorene-export --centres RESU.d prints them)".into());
            }
            if let Some(i) = rf.observe.iter().position(|o| o.kind == "track") {
                return Err(format!("[[observe {}]] track with kind = \"lorene\" needs the stars' centres: add two [[initial_data.star_centre]] entries (lorene-export --centres RESU.d prints them)", i + 1));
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
/// (30). Shared: the vertex quantities (46), the cells' stress-energy (11), the face fluxes (15) and the rates (5).
pub(super) fn gpu_doubles(cowling: bool) -> (f64, f64) {
    let space = if cowling { 0.0 } else { 7.0 * 33.0 + 1.0 };
    (space + 10.0 + 53.0 + 10.0 + 10.0 + 30.0, 46.0 + 11.0 + 15.0 + 5.0)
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
/// box's points and the fluid's primitives at every box's cell centres, both evaluated by LORENE (`nr-run
/// lorene-points` writes both for refined runs), no interpolation.
fn build_fluid_tree_with(rf: &RunFile, lorene: Option<&crate::lorene::LoreneData>) -> Result<FluidTree, String> {
    let mut ft = build_fluid_tree_without_neutrinos(rf, lorene)?;
    match rf.evolution.neutrinos {
        Some(crate::runfile::NeutrinoSpec::Leakage(lk)) => {
            ft.enable_leakage(lk)?;
        }
        Some(crate::runfile::NeutrinoSpec::M1(m)) => ft.enable_m1(m)?,
        None => {}
    }
    Ok(ft)
}

fn build_fluid_tree_without_neutrinos(rf: &RunFile, lorene: Option<&crate::lorene::LoreneData>) -> Result<FluidTree, String> {
    let Some(spec) = rf.evolution.mhd else { return build_hydro_tree(rf, lorene) };
    // the magnetic field (roadmap 0.10): A_φ = A_b ϖ² max(P − P_cut, 0)^n_s about each star's centre (the nearest
    // one), P the pressure at the edge, P_cut a fraction of the star's central pressure; with b_max or e_mag the
    // amplitude follows from a first build with A_b = 1 (B is linear in A_b, E_mag quadratic)
    let (_, _, stars, _, _) = stars_of(rf, lorene)?;
    let centres: Vec<[f64; 3]> = match (&rf.initial_data, lorene) {
        (InitialDataSpec::Lorene(l), _) => {
            if l.star_centres.is_empty() {
                return Err("[fluid] mhd = true with kind = \"lorene\" needs the stars' centres (two [[initial_data.star_centre]] entries; lorene-export --centres RESU.d prints them): the field is laid out about them".into());
            }
            l.star_centres.clone()
        }
        _ => stars.iter().map(|s| s.position).collect(),
    };
    let dt0 = rf.evolution.courant * rf.grid.spacing;
    // IllinoisGRMHD's limits ([`crate::mhd::MhdParams`]): the cold curve of a Γ-law is the polytrope of the initial
    // data (K of the star, the first star's for `stars`); LORENE's Γ-law data carry none (the pressure limits off)
    let k_cold = match &rf.initial_data {
        InitialDataSpec::Tov { k, eos: None, .. } => *k,
        InitialDataSpec::Stars { stars, eos: None, .. } => stars.first().map_or(0.0, |s| s.k),
        _ => 0.0,
    };
    let params = crate::mhd::MhdParams {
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
            let (ax, ay) = crate::mhd::star_potential(x, centres[k], p, field.p_cut * pc[k], field.n_s, a_b);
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
fn build_hydro_tree(rf: &RunFile, lorene: Option<&crate::lorene::LoreneData>) -> Result<FluidTree, String> {
    let (eos, rho_atm, stars, pressure_factor, velocity) = stars_of(rf, lorene)?;
    let mut r = layout(rf)?;
    if let (InitialDataSpec::Lorene(spec), Some(d)) = (&rf.initial_data, lorene) {
        let hw = (rf.grid.points - 1) as f64 / 2.0 * rf.grid.spacing;
        let off = rf.grid.centre.iter().fold(0.0f64, |m, c| m.max(c.abs()));
        if hw - off < d.half_width_needed() {
            return Err(format!("[grid] level 0 (half-width {hw:.2} about {:?}) does not hold the two stars with a margin: use a half-width of at least {:.2} about the origin", rf.grid.centre, d.half_width_needed()));
        }
        tracked_stars(rf, Some(d), &[])?;
        let lapse = if rf.gauge.pre_collapsed_lapse { crate::punctures::InitialLapse::PreCollapsed } else { crate::punctures::InitialLapse::One };
        for node in r.levels.iter_mut().flatten() {
            fill_lorene(&mut node.grid, node.origin, d, spec, lapse)?;
            d.check_covers(crate::lorene::cell_centres(node.grid.n() - 1, node.grid.h(), node.origin))
                .map_err(|e| format!("{e} (the cell centres of a refined fluid run: write the points again with this version's nr-run lorene-points)"))?;
        }
        return FluidTree::with_atmosphere(r, eos, rho_atm, rf.evolution.atmosphere, |x| d.primitive(x), rf.gauge.params, rf.evolution.dissipation, rf.evolution.cowling, rf.evolution.fluid_scheme);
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
    FluidTree::with_atmosphere(r, eos, rho_atm, rf.evolution.atmosphere, prim, rf.gauge.params, rf.evolution.dissipation, rf.evolution.cowling, rf.evolution.fluid_scheme)
}

/// The stars the run tracks: the TOV stars of `kind = "tov"` and `"stars"`; for imported data the centres of the
/// run file (none when not given), checked against the data set to a cell of the finest level.
fn tracked_stars(rf: &RunFile, lorene: Option<&crate::lorene::LoreneData>, stars: &[MovingStar]) -> Result<Vec<TrackedStar>, String> {
    match (&rf.initial_data, lorene) {
        (InitialDataSpec::Lorene(spec), Some(d)) => {
            let finest = rf.grid.spacing / (1u64 << (rf.grid.levels - 1)) as f64;
            d.stars_at(&spec.star_centres, finest).map_err(|e| format!("{}: {e}", spec.file))
        }
        _ => Ok(stars.iter().map(|s| s.tracked()).collect()),
    }
}

/// The run's own state besides the tree: the stars' positions, the observers' next times, the horizons' radii,
/// the tracers.
struct RunVars<'a> {
    tracked: &'a [[f64; 3]],
    next: &'a [f64],
    horizon_r: &'a [f64],
    tracers: &'a [Option<crate::tracers::TracerObserver>],
}

fn save(path: &Path, identity: &str, step: usize, ft: &FluidTree, v: RunVars, out: &RunOutput) -> Result<(), String> {
    let RunVars { tracked, next, horizon_r, tracers } = v;
    let mut c = Ck(CK_TREE_FLUID_MAGIC.to_vec());
    c.bytes(identity.as_bytes());
    c.u64(step as u64);
    c.f64s(&[ft.tree.t]);
    c.u64(ft.tree.levels.len() as u64);
    for (l, level) in ft.tree.levels.iter().enumerate() {
        c.u64(level.len() as u64);
        for (i, nd) in level.iter().enumerate() {
            c.u64(nd.grid.n() as u64);
            c.f64s(&nd.origin);
            c.u64(nd.parent as u64);
            c.f64s(nd.grid.raw());
            match ft.tree.older(l, i) {
                Some(o) => {
                    c.u64(1);
                    c.f64s(o);
                }
                None => c.u64(0),
            }
            let f = &ft.fluids[l][i];
            c.f64s(&f.u.iter().flatten().copied().collect::<Vec<_>>());
            c.f64s(&f.q.iter().flatten().copied().collect::<Vec<_>>());
            if f.mhd.is_some() {
                c.f64s(&f.mag);
            }
            if !f.dye.is_empty() {
                // a tabulated EOS (0.10): D Y_e, Y_e and ln T as well (other runs' checkpoints unchanged)
                c.f64s(&f.dye);
                c.f64s(&f.ye);
                c.f64s(&f.temp);
            }
            if !f.tau.is_empty() {
                // neutrino leakage: the optical depths
                c.f64s(&f.tau.iter().flatten().copied().collect::<Vec<_>>());
            }
            if !f.rad.is_empty() {
                // M1: the radiation and the closure's χ
                c.f64s(&f.rad.iter().flatten().copied().collect::<Vec<_>>());
                c.f64s(&f.chi.iter().flatten().copied().collect::<Vec<_>>());
            }
        }
    }
    if ft.m1.is_some() {
        c.f64s(&ft.m1_left);
        c.u64(ft.m1_fallbacks as u64);
    }
    c.f64s(&tracked.iter().flatten().copied().collect::<Vec<_>>());
    c.f64s(next);
    c.f64s(horizon_r);
    c.bytes(&out.to_bytes()?);
    for tb in tracers.iter().flatten() {
        c.f64s(&tb.to_f64s());
    }
    let tmp = path.with_extension("ckpt.tmp");
    std::fs::write(&tmp, &c.0).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

type Restored = (usize, Vec<[f64; 3]>, Vec<f64>, Vec<f64>, RunOutput);

fn load(path: &Path, identity: &str, ft: &mut FluidTree, tracers: &mut [Option<crate::tracers::TracerObserver>]) -> Result<Option<Restored>, String> {
    let Ok(bytes) = std::fs::read(path) else { return Ok(None) };
    let mut c = CkRead(&bytes, 0);
    if c.take(8)? != CK_TREE_FLUID_MAGIC {
        return Err(format!("{}: not a checkpoint of a refined fluid run", path.display()));
    }
    if c.bytes()? != identity.as_bytes() {
        return Err(format!("{}: written by a different run file; remove it to start again", path.display()));
    }
    let step = c.u64()? as usize;
    let t = c.f64s()?[0];
    let n_levels = c.u64()? as usize;
    let tab = ft.has_ye();
    let leak = ft.leakage.is_some();
    let m1 = ft.m1.is_some();
    let mut layout = Vec::new();
    let mut data = Vec::new();
    for _ in 0..n_levels {
        let nb = c.u64()? as usize;
        let mut lv = Vec::new();
        let mut dv = Vec::new();
        for _ in 0..nb {
            let n = c.u64()? as usize;
            let o = c.f64s()?;
            let parent = c.u64()? as usize;
            let raw = c.f64s()?;
            let older = if c.u64()? == 1 { Some(c.f64s()?) } else { None };
            let (u, q) = (c.f64s()?, c.f64s()?);
            let mag = if ft.mhd() { c.f64s()? } else { Vec::new() };
            let ye = if tab { Some((c.f64s()?, c.f64s()?, c.f64s()?)) } else { None };
            let tau = if leak { Some(c.f64s()?) } else { None };
            let rad = if m1 { Some((c.f64s()?, c.f64s()?)) } else { None };
            lv.push((n, [o[0], o[1], o[2]], parent));
            dv.push((raw, older, u, q, mag, ye, tau, rad));
        }
        layout.push(lv);
        data.push(dv);
    }
    if m1 {
        let left = c.f64s()?;
        ft.m1_left = std::array::from_fn(|k| left[k]);
        ft.m1_fallbacks = c.u64()? as usize;
    }
    ft.tree.set_layout(&layout)?;
    ft.tree.t = t;
    let template = ft.fluids[0][0].clone();
    let mut fluids = Vec::new();
    for (l, dv) in data.into_iter().enumerate() {
        let mut lv = Vec::new();
        for (i, (raw, older, u, q, mag, ye, tau, rad)) in dv.into_iter().enumerate() {
            let nd = &mut ft.tree.levels[l][i];
            if raw.len() != nd.grid.raw().len() {
                return Err("checkpoint: box sizes differ".into());
            }
            nd.grid.raw_mut().copy_from_slice(&raw);
            let atm = template.atmosphere();
            // (with the run's scheme and atmosphere: its ghost cells, 4 with the higher-order reconstructions, decide
            // which cells are active)
            let mut f = CellFluid::with_atmosphere(template.eos, &nd.grid, nd.origin, template.rho_atm, template.atm, |_| atm, template.scheme);
            f.excision_lapse = template.excision_lapse;
            f.excision_centre = template.excision_centre;
            if let Some(params) = template.mhd {
                f.enable_mhd(params, &nd.grid, |_, _| [0.0; 3]);
                if mag.len() != f.mag.len() {
                    return Err("checkpoint: magnetic state sizes differ".into());
                }
                f.mag = mag;
                f.refresh_fields();
            }
            f.u = u.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect();
            f.q = q.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect();
            if let Some((dye, y, t)) = ye {
                f.dye = dye;
                f.ye = y;
                f.temp = t;
            }
            if let Some(tau) = tau {
                f.tau = tau.chunks(6).map(|v| std::array::from_fn(|k| v[k])).collect();
            }
            if let Some((rad, chi)) = rad {
                f.rad = rad.chunks(crate::m1::NR).map(|v| std::array::from_fn(|k| v[k])).collect();
                f.chi = chi.chunks(crate::m1::NS).map(|v| std::array::from_fn(|k| v[k])).collect();
            }
            ft.tree.set_older(l, i, older);
            lv.push(f);
        }
        fluids.push(lv);
    }
    ft.fluids = fluids;
    let tr = c.f64s()?;
    let tracked = tr.chunks(3).map(|v| [v[0], v[1], v[2]]).collect();
    let next = c.f64s()?;
    let horizon_r = c.f64s()?;
    let out = RunOutput::from_bytes(c.bytes()?)?;
    for tb in tracers.iter_mut().flatten() {
        tb.restore(&c.f64s()?)?;
    }
    Ok(Some((step, tracked, next, horizon_r, out)))
}

/// The counters of the run that the checkpoint's binary layout does not hold, as attributes of the output (which the
/// checkpoint carries whole, so its layout is unchanged): M1's failed implicit solves `m1_failures` (and, for the
/// record, `m1_fallbacks`, which the checkpoint holds), the magnetised recovery's resets `covered_resets` and
/// `strong_field_resets`. Set before every checkpoint and at the end; [`restore_counters`] reads them back.
fn note_counters(out: &mut RunOutput, ft: &FluidTree) {
    if ft.m1.is_some() {
        out.set_attr("m1_fallbacks", &ft.m1_fallbacks.to_string());
        out.set_attr("m1_failures", &ft.m1_failures.to_string());
    }
    if ft.fluids[0][0].mhd.is_some() {
        out.set_attr("covered_resets", &ft.covered_resets().to_string());
        out.set_attr("strong_field_resets", &ft.strong_field_resets().to_string());
    }
}

/// The counters of [`note_counters`] from a resumed run's output into `ft` (absent: zero, as before).
fn restore_counters(out: &RunOutput, ft: &mut FluidTree) {
    let get = |k: &str| out.attr(k).and_then(|v| v.parse::<u64>().ok());
    if let Some(v) = get("m1_failures") {
        ft.m1_failures = v as usize;
    }
    if let Some(v) = get("covered_resets") {
        ft.resets_covered = v;
    }
    if let Some(v) = get("strong_field_resets") {
        ft.resets_strong = v;
    }
}

/// The matter source of the constraints at the points of box (l, i): E = (τ + D)/√γ and S_i/√γ from the cells'
/// conserved variables averaged to the points.
fn point_source(f: &CellFluid) -> Vec<[f64; 5]> {
    f.at_points(&f.u)
}

pub(super) fn run_refined_fluid(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> Result<(), String> {
    for o in &rf.observe {
        if !["constraints", "adm", "fluid", "horizon", "fields", "track", "tracers", "waves", "neutrinos", "magnetic"].contains(&o.kind.as_str()) {
            return Err(format!("observer '{}' is not available for stars (constraints, adm, fluid, horizon, fields, track, tracers, waves, neutrinos, magnetic)", o.kind));
        }
        if o.kind == "magnetic" && rf.evolution.mhd.is_none() {
            return Err("observer 'magnetic' needs the magnetic field ([fluid] mhd = true)".into());
        }
    }
    validate(rf)?;
    if !matches!(rf.evolution.neutrinos, Some(crate::runfile::NeutrinoSpec::M1(_))) {
        for o in rf.observe.iter().filter(|o| o.kind == "fields") {
            if let Some(f) = o.keys.get("fields").and_then(|v| v.as_array()).and_then(|a| a.iter().find(|f| f.as_str().is_some_and(|f| f.starts_with("nu_")))) {
                return Err(format!("fields observer: {f} needs the M1 transport ([neutrinos] scheme = \"m1\")"));
            }
        }
    }
    check_stars(rf)?;
    std::fs::create_dir_all(out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| format!("{}: {e}", ck_dir.display()))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = format!("{rf:?}");
    let lorene = lorene_of(rf)?;
    let (_, rho_atm, stars, _, _) = stars_of(rf, lorene.as_ref())?;
    let followed = tracked_stars(rf, lorene.as_ref(), &stars)?;
    let mut ft = build_fluid_tree_without_neutrinos(rf, lorene.as_ref())?;
    let mut leak_note = None;
    match rf.evolution.neutrinos {
        Some(crate::runfile::NeutrinoSpec::Leakage(lk)) => {
            let (its, change) = ft.enable_leakage(lk)?;
            let note = format!("neutrino leakage (crate::neutrinos): initial optical depths after {its} sweeps, relative change {change:.1e}");
            log(&format!("{name}: {note}"));
            leak_note = Some(note);
        }
        Some(crate::runfile::NeutrinoSpec::M1(m)) => {
            ft.enable_m1(m)?;
            leak_note = Some(format!("M1 transport (crate::m1): radiation {} at the start", if m.initial == crate::m1::Initial::Zero { "zero" } else { "in equilibrium with the matter" }));
        }
        None => {}
    }
    let excision_lapse = rf.evolution.fluid_excision_lapse.unwrap_or(crate::fluid3d::DEFAULT_EXCISION_LAPSE);
    let centre = rf.grid.centre;
    // the excised region: about the centre of the horizon observer (its `centre` key, else the grid centre)
    let horizon_centre = |o: &ObserveSpec| -> [f64; 3] {
        o.keys.get("centre").and_then(|v| v.as_array()).and_then(|a| {
            let v: Vec<f64> = a.iter().filter_map(|x| x.as_float().or(x.as_integer().map(|i| i as f64))).collect();
            (v.len() == 3).then(|| [v[0], v[1], v[2]])
        })
        .unwrap_or(centre)
    };
    let mut out = RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    if let Some(n) = &leak_note {
        out.set_attr("neutrinos", n);
    }
    let mut desc: Vec<String> = stars
        .iter()
        .map(|s| format!("TOV {}, rho_c: M = {:.6}, R = {:.4} (areal) at {:?} moving with {:?}", s.tov.describe_eos(), s.tov.mass, s.tov.radius, s.position, s.velocity))
        .collect();
    if let Some(d) = &lorene {
        // the imported stars on the grid against the data set's own masses (roadmap 5g), as on one level: the
        // conformally flat ADM mass on level 0
        let g0 = &ft.tree.levels[0][0].grid;
        // (0.9 of the half-width as on one level, but at least four points inside: the derivatives of ψ are not
        // taken at the outer two)
        let half0 = (g0.n() - 1) as f64 / 2.0 * g0.h();
        let r_m = (0.9 * half0).min(half0 - 4.0 * g0.h());
        let m_adm = crate::lorene::adm_mass_conformally_flat(g0, r_m, 24);
        let note = format!(
            "{}; on this grid: baryon mass {:.5} (data set {:.5}), ADM mass {m_adm:.5} (conformally flat, level 0, r = {r_m:.2}; data set {:.5})",
            d.describe(),
            ft.rest_mass(),
            d.info.baryon_masses[0] + d.info.baryon_masses[1],
            d.info.adm_mass
        );
        log(&format!("{name}: {note}"));
        desc.push(note);
    }
    out.set_attr(
        "star",
        &format!("{}; {} levels, cell-centred fluid with refluxing; {}", desc.join("; "), rf.grid.levels, if rf.evolution.cowling { "Cowling" } else { "coupled to Z4c" }),
    );
    let names: Vec<String> = rf
        .observe
        .iter()
        .enumerate()
        .map(|(i, o)| if rf.observe.iter().filter(|p| p.kind == o.kind).count() > 1 { format!("{}_{}", o.kind, i + 1) } else { o.kind.clone() })
        .collect();
    let fobs: Vec<Option<crate::fields_output::FieldsObserver>> = rf
        .observe
        .iter()
        .zip(&names)
        .map(|(o, n)| (o.kind == "fields").then(|| crate::fields_output::FieldsObserver::new(o, n, name, out_dir, rf.grid.levels, true, centre)).transpose())
        .collect::<Result<_, _>>()?;
    for f in fobs.iter().flatten() {
        f.declare(&mut out);
    }
    // tracers (roadmap 5l): their series are declared when they are placed, at the first step
    let mut tobs = crate::tracers::observers(&rf.observe, &names, rf.evolution.courant * rf.grid.spacing)?;
    for (o, n) in rf.observe.iter().zip(&names) {
        let cols: Vec<String> = match o.kind.as_str() {
            "fields" | "tracers" => continue,
            "constraints" => vec!["t".into(), "H_rms".into(), "M_rms".into()],
            "adm" => vec!["t".into(), "M_ADM".into(), "J_z".into()],
            "horizon" => ["t", "M_irr", "mean_radius", "residual", "rest_mass_outside"].map(String::from).to_vec(),
            "waves" => waves_columns(o, &ft.tree),
            "track" => std::iter::once("t".to_string()).chain((1..=followed.len()).flat_map(|i| [format!("x{i}"), format!("y{i}"), format!("z{i}")])).collect(),
            // luminosities (erg/s), number rates (1/s), mean energies (MeV); nux: the four heavy species together;
            // with M1 per extraction radius (what crosses the sphere)
            // and the run's counts so far of the implicit solves that fell back to χ = 1/3 and of those that failed
            // (FluidTree::m1_fallbacks, m1_failures)
            "neutrinos" if ft.m1.is_some() => std::iter::once("t".to_string())
                .chain(super::wave_radii(o, &ft.tree).iter().flat_map(|r| ["L_nue", "L_anue", "L_nux", "N_nue", "N_anue", "N_nux", "E_nue", "E_anue", "E_nux"].map(|c| format!("r{r}_{c}"))))
                .chain(["m1_fallbacks".to_string(), "m1_failures".to_string()])
                .collect(),
            "neutrinos" => ["t", "L_nue", "L_anue", "L_nux", "N_nue", "N_anue", "N_nux", "E_nue", "E_anue", "E_nux"].map(String::from).to_vec(),
            "magnetic" => ["t", "E_mag", "divB_max", "divB_L2", "B_max"].map(String::from).to_vec(),
            _ => ["t", "rho_c", "rho_max", "rest_mass", "alpha_c"].map(String::from).to_vec(),
        };
        let refs: Vec<&str> = cols.iter().map(|c| c.as_str()).collect();
        out.declare(n, &refs);
    }
    let dt = rf.evolution.courant * rf.grid.spacing;
    let steps = (rf.evolution.t_end / dt).round() as usize;
    let mut next: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut horizon_r: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut tracked: Vec<[f64; 3]> = followed.iter().map(|s| s.position).collect();
    let mut first = 0usize;
    ft.set_excision(excision_lapse, 0.0, centre);
    if let Some((step, tr, nx, hr, saved)) = load(&ck_path, &identity, &mut ft, &mut tobs)? {
        first = step;
        tracked = tr;
        next = nx;
        horizon_r = hr;
        out = saved;
        restore_counters(&out, &mut ft);
        log(&format!("{name}: resuming at step {first} (t = {})", first as f64 * dt));
    }
    // the excised region: inside the largest of the horizons last found, about its observer's centre
    let excision = |hr: &[f64]| -> (f64, [f64; 3]) {
        if excision_lapse <= 0.0 {
            return (0.0, centre);
        }
        let mut best = (0.0f64, centre);
        for (i, o) in rf.observe.iter().enumerate() {
            if o.kind == "horizon" && hr[i] > best.0 {
                best = (hr[i], horizon_centre(o));
            }
        }
        best
    };
    let (mut r_exc, c_exc) = excision(&horizon_r);
    ft.set_excision(excision_lapse, r_exc, c_exc);
    // on the GPU, the processor objects are brought up to date only when an observer, a tracer step or a
    // checkpoint needs them (or at the end), and D and ρ after every step when the stars are tracked; the steps
    // are the same, so the output is the same bit for bit (the tracers too: they read the state copied back at
    // each of their steps, `TracerObserver::is_step`)
    let mut gpu = match rf.evolution.device.as_str() {
        "gpu" => {
            let make = opts.refined_fluid_gpu.ok_or("[evolution] device = \"gpu\": this program has no GPU stepper for stars on refined levels (use nr-run)")?;
            log(&format!("{name}: evolving the stars on the GPU"));
            Some(make(&ft)?)
        }
        _ => None,
    };
    let follow_from = rf.grid.chains_from.or(rf.grid.follow.map(|_| rf.grid.follow_from));
    // the stars' centres are needed by the boxes following them and by the `track` observer
    let tracking = follow_from.is_some() || rf.observe.iter().any(|o| o.kind == "track");
    let start = std::time::Instant::now();
    let (mut last_write, mut last_ck) = (std::time::Instant::now(), std::time::Instant::now());
    for s in first..=steps {
        let t = s as f64 * dt;
        let stop_now = opts.stop_after_steps.is_some_and(|k| s == k && s > first);
        let ck_due = s > first && (stop_now || last_ck.elapsed().as_secs_f64() > 60.0 * opts.checkpoint_minutes);
        let mut fresh = true;
        if let Some(g) = gpu.as_mut() {
            let obs_due = rf.observe.iter().enumerate().any(|(i, _)| t + 1e-9 >= next[i]) || tobs.iter().flatten().any(|tb| tb.is_step(s));
            fresh = s == first || ck_due || obs_due || s == steps;
            if fresh && s > first {
                g.download_into(&mut ft)?;
            }
        }
        if ck_due {
            note_counters(&mut out, &ft);
            save(&ck_path, &identity, s, &ft, RunVars { tracked: &tracked, next: &next, horizon_r: &horizon_r, tracers: &tobs }, &out)?;
            out.write(&path)?;
            last_ck = std::time::Instant::now();
            if stop_now {
                log(&format!("== {name}: stopped at step {s} with a checkpoint"));
                return Ok(());
            }
        }
        for (i, o) in rf.observe.iter().enumerate() {
            if let Some(tb) = tobs[i].as_mut() {
                tb.at_step(&ft, s, t, &mut next[i], o.every, &mut out)?;
                continue;
            }
            if t + 1e-9 < next[i] {
                continue;
            }
            next[i] += o.every;
            let row: Vec<f64> = match o.kind.as_str() {
                "constraints" => {
                    let l = key_usize(o, "level", ft.tree.levels.len()).clamp(1, ft.tree.levels.len()) - 1;
                    let bi = box_at(&ft.tree, l, centre);
                    let nd = &ft.tree.levels[l][bi];
                    let src_pts = point_source(&ft.fluids[l][bi]);
                    let n = nd.grid.n();
                    let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                        let w = src_pts[(ix * n + iy) * n + iz];
                        ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                    };
                    let local: [f64; 3] = std::array::from_fn(|a| centre[a] - nd.origin[a]);
                    let hw = nd.half_width();
                    let cs = nd.grid.constraints_in_shell_with(local, key_f64(o, "r_in", 0.0), key_f64(o, "r_out", 0.8 * hw), Some(&src));
                    vec![t, cs.hamiltonian_rms, cs.momentum_rms]
                }
                "adm" => {
                    let g0 = &ft.tree.levels[0][0];
                    let (rad, nt) = (key_f64(o, "radius", 0.8 * g0.half_width()), key_usize(o, "n_theta", 16));
                    vec![t, g0.grid.adm_mass(rad, nt), g0.grid.adm_angular_momentum_z(rad, nt)]
                }
                "fields" => {
                    let mut prims = Vec::new();
                    let mut srcs = Vec::new();
                    let mut rads = Vec::new();
                    let mut mags = Vec::new();
                    for (l, lv) in ft.fluids.iter().enumerate() {
                        for (b, f) in lv.iter().enumerate() {
                            prims.push((l, b, f.at_points(&f.q)));
                            srcs.push(point_source(f));
                            rads.push(f.rad_points());
                            mags.push(f.mhd.is_some().then(|| f.at_points(&f.magnetic_cells())));
                        }
                    }
                    let closures: Vec<Box<crate::z4c_grid::ExternalSource>> = srcs
                        .iter()
                        .zip(&prims)
                        .map(|(sp, (l, b, _))| {
                            let n = ft.tree.levels[*l][*b].grid.n();
                            Box::new(move |ix: usize, iy: usize, iz: usize, sg: f64| {
                                let w = sp[(ix * n + iy) * n + iz];
                                ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                            }) as Box<crate::z4c_grid::ExternalSource>
                        })
                        .collect();
                    let views: Vec<crate::fields_output::BoxView> = prims
                        .iter()
                        .zip(&closures)
                        .zip(&rads)
                        .zip(&mags)
                        .map(|((((l, b, q), src), r), m)| {
                            let nd = &ft.tree.levels[*l][*b];
                            crate::fields_output::BoxView { level: *l, index: *b, grid: &nd.grid, origin: nd.origin, fluid: Some(q), source: Some(&**src), rad: (!r.is_empty()).then_some(r.as_slice()), magnetic: m.as_deref() }
                        })
                        .collect();
                    fobs[i].as_ref().unwrap().observe(&mut out, t, &views)?;
                    continue;
                }
                "horizon" => {
                    let hc = horizon_centre(o);
                    let (l, bi) = match o.keys.get("level").and_then(|v| v.as_integer()) {
                        Some(k) => {
                            let l = (k as usize).clamp(1, ft.tree.levels.len()) - 1;
                            (l, box_at(&ft.tree, l, hc))
                        }
                        None => ft.finest_at(hc),
                    };
                    let nd = &ft.tree.levels[l][bi];
                    let local: [f64; 3] = std::array::from_fn(|a| hc[a] - nd.origin[a]);
                    let hs = HorizonSettings { l_max: key_usize(o, "l_max", 4), n_theta: 2 * key_usize(o, "l_max", 4) + 2, tol: 1e-7, ..Default::default() };
                    let r0 = if horizon_r[i] > 0.0 { horizon_r[i] } else { key_f64(o, "r0", 1.0) };
                    match find_horizon(&nd.grid, local, r0, &hs) {
                        Some(h) => {
                            horizon_r[i] = h.mean_radius;
                            vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, ft.rest_mass_outside(hc, h.mean_radius)]
                        }
                        None => vec![t, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
                    }
                }
                "track" => std::iter::once(t).chain(tracked.iter().flatten().copied()).collect(),
                "neutrinos" if ft.m1.is_some() => {
                    let mut row = vec![t];
                    for r in super::wave_radii(o, &ft.tree) {
                        let l = ft.m1_luminosities(centre, r, key_usize(o, "n_theta", 16), gpu.is_some());
                        let e = |k: usize| if l[3 + k] > 0.0 { l[k] / l[3 + k] / crate::neutrinos::MEV_ERG } else { 0.0 };
                        row.extend([l[0], l[1], l[2], l[3], l[4], l[5], e(0), e(1), e(2)]);
                    }
                    row.extend([ft.m1_fallbacks as f64, ft.m1_failures as f64]);
                    row
                }
                "neutrinos" => {
                    let l = ft.luminosities(gpu.is_some());
                    let e = |k: usize| if l[3 + k] > 0.0 { l[k] / l[3 + k] / crate::neutrinos::MEV_ERG } else { 0.0 };
                    vec![t, l[0], l[1], l[2], l[3], l[4], l[5], e(0), e(1), e(2)]
                }
                "waves" => waves_row(o, &ft.tree, t),
                "magnetic" => {
                    let (e, dmax, dl2, bmax) = ft.magnetic_diagnostics();
                    vec![t, e, dmax, dl2, bmax]
                }
                _ => vec![t, ft.density_at(centre), ft.max_density(), ft.rest_mass(), ft.lapse_at(centre)],
            };
            out.push(&names[i], &row);
        }
        // a horizon found (or grown) moves the edge of the excised region
        let (r_new, c_new) = excision(&horizon_r);
        if r_new != r_exc {
            r_exc = r_new;
            ft.set_excision(excision_lapse, r_exc, c_new);
            if let Some(g) = gpu.as_mut() {
                g.set_excision(excision_lapse, r_exc, c_new);
            }
        }
        if s % 10 == 0 {
            log(&format!("{name}: t = {t:.3} / {} ({:.0} s)", rf.evolution.t_end, start.elapsed().as_secs_f64()));
        }
        let finite = !fresh
            || ft.tree.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite())) && ft.fluids.iter().flatten().all(|f| f.u.iter().flatten().all(|v| v.is_finite()));
        if !finite {
            out.set_attr("result", &format!("non-finite state at t = {t}"));
            out.write(&path)?;
            return Err(format!("non-finite state at t = {t}"));
        }
        if last_write.elapsed().as_secs() > 300 {
            out.write(&path)?;
            last_write = std::time::Instant::now();
        }
        if s < steps {
            let r = match gpu.as_mut() {
                Some(g) => g.step(dt),
                None => ft.step(dt),
            };
            if let Err(e) = r {
                note_counters(&mut out, &ft);
                out.set_attr("result", &format!("failed at t = {t}: {e}"));
                out.write(&path)?;
                return Err(format!("t = {t}: {e}"));
            }
            if out.attr("fluid_excision").is_none() && gpu.as_ref().map_or(ft.excised(), |g| g.excised()) {
                let note = format!("fluid held at the atmosphere where α < {excision_lapse} inside the apparent horizon (r < {r_exc:.3}; there also where its recovery fails), from t = {t}");
                log(&format!("{name}: {note}"));
                out.set_attr("fluid_excision", &note);
            }
            // the stars' centres of rest mass (the matter above 10⁻³ of each star's central density within its
            // radius of the last centre), and the boxes following them
            // (on the GPU only when they are needed: no D and ρ are downloaded otherwise)
            if let (Some(g), true) = (gpu.as_mut(), tracking) {
                g.download_density(&mut ft)?;
            }
            if gpu.is_none() || tracking {
                for (p, st) in tracked.iter_mut().zip(&followed) {
                    let rho_min = (1e-3 * st.rho_c).max(100.0 * rho_atm);
                    if let Some(c) = ft.centre_of_mass(*p, st.radius, rho_min) {
                        *p = c;
                    }
                }
            }
            let t_now = (s + 1) as f64 * dt;
            if let Some(from) = follow_from {
                let target = match (rf.grid.chains_from, rf.grid.follow) {
                    (Some(_), _) => FollowTarget::Punctures(&tracked),
                    (None, Some(crate::runfile::Follow::Puncture(k))) => FollowTarget::Point(tracked[k - 1]),
                    _ => {
                        let k = tracked.len() as f64;
                        FollowTarget::Point(std::array::from_fn(|a| tracked.iter().map(|p| p[a]).sum::<f64>() / k))
                    }
                };
                let before: Vec<usize> = ft.tree.levels.iter().map(|l| l.len()).collect();
                match gpu.as_mut() {
                    Some(g) => g.follow(&mut ft, from, target),
                    None => ft.follow_to(from, target),
                }
                .map_err(|e| format!("t = {t_now}: {e}"))?;
                let after: Vec<usize> = ft.tree.levels.iter().map(|l| l.len()).collect();
                if after != before {
                    log(&format!("{name}: t = {t_now:.3}: boxes merged, now {after:?} per level"));
                }
            }
        }
    }
    note_counters(&mut out, &ft);
    out.set_attr("result", &format!("completed to t = {}", rf.evolution.t_end));
    out.write(&path)?;
    let _ = std::fs::remove_file(&ck_path);
    log(&format!("== {name}: completed in {:.0} s, {}", start.elapsed().as_secs_f64(), path.display()));
    Ok(())
}

#[cfg(test)]
mod tests;
