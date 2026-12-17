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
/// (30), the covered and composite masks (two 4-byte integers: 1). Shared: the vertex quantities (46), the cells'
/// stress-energy (11), the face fluxes (15), the rates (5) and the budget's per-cell path and change of D (1.5).
pub(super) fn gpu_doubles(cowling: bool) -> (f64, f64) {
    let space = if cowling { 0.0 } else { 7.0 * 33.0 + 1.0 };
    (space + 10.0 + 53.0 + 10.0 + 10.0 + 30.0 + 1.0, 46.0 + 11.0 + 15.0 + 5.0 + 1.5)
}

/// The GPU memory of the failure ring ([`crate::failure::FAILURE_RING_STEPS`] copies of every finest box's spacetime
/// with its source fields, 33 per point unless Cowling, and its conserved variables, 5 per cell), in doubles, for
/// finest boxes of `n` points each (`boxes` of them). It is switched on when a horizon exists; a copy the card has no
/// memory for switches it off with a line in the log (review 1.1).
pub(super) fn gpu_ring_doubles(cowling: bool, n: usize, boxes: usize) -> f64 {
    let space = if cowling { 0.0 } else { 33.0 * (n * n * n) as f64 };
    crate::failure::FAILURE_RING_STEPS as f64 * boxes as f64 * (space + 5.0 * ((n - 1) * (n - 1) * (n - 1)) as f64)
}

/// Build the tree of `rf` with the stars' spacetime and fluid.
pub(super) fn build_fluid_tree(rf: &RunFile) -> Result<FluidTree, String> {
    build_fluid_tree_with(rf, lorene_of(rf)?.as_ref())
}

/// [`build_fluid_tree`] with the imported data already read ([`lorene_of`]). LORENE data: the spacetime at every
/// box's points and the fluid's primitives at every box's cell centres, both evaluated by LORENE (`roemer
/// lorene-points` writes both for refined runs), no interpolation.
fn build_fluid_tree_with(rf: &RunFile, lorene: Option<&crate::lorene::LoreneData>) -> Result<FluidTree, String> {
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
                .map_err(|e| format!("{e} (the cell centres of a refined fluid run: write the points again with this version's roemer lorene-points)"))?;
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
        }
    }
    c.f64s(&tracked.iter().flatten().copied().collect::<Vec<_>>());
    c.f64s(next);
    c.f64s(horizon_r);
    c.bytes(&out.to_bytes()?);
    for tb in tracers.iter().flatten() {
        c.f64s(&tb.to_f64s());
    }
    super::write_checkpoint(path, &c.0)
}

/// What a checkpoint holds besides the tree: its run file's identity, the step, the stars' positions, the observers'
/// next times and horizon radii, the output, and one state per tracer observer.
struct Saved {
    step: usize,
    tracked: Vec<[f64; 3]>,
    next: Vec<f64>,
    horizon_r: Vec<f64>,
    out: RunOutput,
    tracers: Vec<Vec<f64>>,
}

/// Read the checkpoint at `path` into `ft` (None if there is none), after `accept` has accepted its run file's
/// identity (the same run file to resume; [`crate::checkpoint::identity_v1::check_branch`] to branch).
fn load(path: &Path, ft: &mut FluidTree, accept: &mut dyn FnMut(&str) -> Result<(), String>) -> Result<Option<Saved>, String> {
    let Ok(bytes) = std::fs::read(path) else { return Ok(None) };
    let mut c = CkRead(&bytes, 0);
    if c.take(8)? != CK_TREE_FLUID_MAGIC {
        return Err(format!("{}: not a checkpoint of a refined fluid run", path.display()));
    }
    let identity = c.bytes()?;
    accept(&String::from_utf8_lossy(&identity)).map_err(|e| format!("{}: {e}", path.display()))?;
    let step = c.u64()? as usize;
    let t = c.f64s()?[0];
    let n_levels = c.u64()? as usize;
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
            lv.push((n, [o[0], o[1], o[2]], parent));
            dv.push((raw, older, u, q));
        }
        layout.push(lv);
        data.push(dv);
    }
    ft.tree.set_layout(&layout)?;
    ft.tree.t = t;
    let template = ft.fluids[0][0].clone();
    let mut fluids = Vec::new();
    for (l, dv) in data.into_iter().enumerate() {
        let mut lv = Vec::new();
        for (i, (raw, older, u, q)) in dv.into_iter().enumerate() {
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
            f.u = u.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect();
            f.q = q.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect();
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
    let mut tracers = Vec::new();
    while c.1 < bytes.len() {
        tracers.push(c.f64s()?);
    }
    Ok(Some(Saved { step, tracked, next, horizon_r, out, tracers }))
}

/// The `horizon` observer's faster cadence in a collapse: (`fast_below_lapse`, default 0.3, 0 turns it off;
/// `fast_every`, default a quarter of `every`, not below the coarse step `dt`). Once the lapse at the observer's
/// centre has fallen below the first, the horizon is searched every `fast_every`.
pub(crate) fn horizon_cadence(o: &ObserveSpec, dt: f64) -> (f64, f64) {
    (key_f64(o, "fast_below_lapse", 0.3), key_f64(o, "fast_every", 0.25 * o.every).max(dt))
}

/// The matter source of the constraints at the points of box (l, i): E = (τ + D)/√γ and S_i/√γ from the cells'
/// conserved variables averaged to the points.
fn point_source(f: &CellFluid) -> Vec<[f64; 5]> {
    f.at_points(&f.u)
}

pub(super) fn run_refined_fluid(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> Result<(), String> {
    for o in &rf.observe {
        if !["constraints", "adm", "fluid", "horizon", "fields", "track", "tracers", "waves"].contains(&o.kind.as_str()) {
            return Err(format!("observer '{}' is not available for stars (constraints, adm, fluid, horizon, fields, track, tracers, waves)", o.kind));
        }
    }
    validate(rf)?;
    check_stars(rf)?;
    std::fs::create_dir_all(out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| format!("{}: {e}", ck_dir.display()))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = super::checkpoint_identities(rf);
    let lorene = lorene_of(rf)?;
    let (_, rho_atm, stars, _, _) = stars_of(rf, lorene.as_ref())?;
    let followed = tracked_stars(rf, lorene.as_ref(), &stars)?;
    let mut ft = build_fluid_tree_with(rf, lorene.as_ref())?;
    let excision_lapse = rf.evolution.fluid_excision_lapse.unwrap_or(crate::fluid3d::DEFAULT_EXCISION_LAPSE);
    let centre = rf.grid.centre;
    // the excised region: about the centre of the horizon observer (its `centre` key, else the grid centre)
    let horizon_centre = |o: &ObserveSpec| -> [f64; 3] {
        o.keys.get("centre").and_then(|v| v.as_array()).map_or(centre, |a| {
            let v: Vec<f64> = a.iter().map(|x| x.as_float().or(x.as_integer().map(|i| i as f64)).expect("centre: three numbers, checked when the run file was read")).collect();
            [v[0], v[1], v[2]]
        })
    };
    let mut out = RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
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
            _ => ["t", "rho_c", "rho_max", "rest_mass", "alpha_c"].map(String::from).to_vec(),
        };
        let refs: Vec<&str> = cols.iter().map(|c| c.as_str()).collect();
        out.declare(n, &refs);
    }
    // the rest-mass budget (fluid_budget): a row at each output of the first `fluid` observer
    let budget_obs = rf.observe.iter().position(|o| o.kind == "fluid");
    if budget_obs.is_some() {
        let cols = crate::fluid_budget::columns();
        out.declare(FLUID_INTERVENTIONS, &cols.iter().map(|c| c.as_str()).collect::<Vec<_>>());
    }
    let dt = rf.evolution.courant * rf.grid.spacing;
    let mut next: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut horizon_r: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut tracked: Vec<[f64; 3]> = followed.iter().map(|s| s.position).collect();
    let mut first = 0usize;
    // the time of step 0: 0, except in a run branched from a checkpoint with another time step, whose steps count
    // from the checkpoint's time (kept in the output's `branch_t0` for its own resumes)
    let mut t0 = 0.0f64;
    ft.set_excision(excision_lapse, 0.0, centre);
    let same_file = |id: &str| if super::same_run(id.as_bytes(), &identity) { Ok(()) } else { Err("written by a different run file; remove it to start again".to_string()) };
    match (ck_path.exists(), &opts.branch_from) {
        (false, Some(from)) => {
            if !from.exists() {
                return Err(format!("--from {}: no such checkpoint", from.display()));
            }
            let mut original = None;
            let saved = load(from, &mut ft, &mut |id| {
                original = Some((crate::checkpoint::identity_v1::check_branch(id, rf)?, id.to_string()));
                Ok(())
            })?
            .ok_or_else(|| format!("--from {}: cannot be read", from.display()))?;
            let (original, original_identity) = original.expect("checked");
            let dt_original = original.courant * rf.grid.spacing;
            let t_ck = saved.step as f64 * dt_original;
            let same_step = dt_original.to_bits() == dt.to_bits();
            if same_step {
                first = saved.step;
            } else {
                t0 = t_ck;
                // the parents' earlier states are a step of the original apart: interpolate linearly in time at the
                // first step, as after a regrid
                for l in 0..ft.tree.levels.len() {
                    for i in 0..ft.tree.levels[l].len() {
                        ft.tree.set_older(l, i, None);
                    }
                }
            }
            tracked = saved.tracked;
            // the original's tracer states belong to its tracer observers, in order
            let tracer_index: Vec<usize> = (0..original.observe.len()).filter(|&j| original.observe[j].contains("kind: \"tracers\"")).collect();
            if tracer_index.len() != saved.tracers.len() || original.tracer_observers() != saved.tracers.len() {
                return Err(format!("--from {}: the tracer states do not match the original's observers", from.display()));
            }
            let mut kept = Vec::new();
            for (i, o) in rf.observe.iter().enumerate() {
                if original.same_observer(i, o) && (tobs[i].is_none() || same_step) {
                    next[i] = saved.next[i];
                    horizon_r[i] = saved.horizon_r[i];
                    if let Some(tb) = tobs[i].as_mut() {
                        let k = tracer_index.iter().position(|&j| j == i).expect("a tracer observer");
                        tb.restore(&saved.tracers[k])?;
                        tb.declare(&mut out);
                    }
                    kept.push((i + 1).to_string());
                } else if o.every > 0.0 {
                    // a new observer: its outputs at the multiples of `every` from the checkpoint's time on
                    let mut n = 0.0;
                    while n < t_ck - 1e-9 {
                        n += o.every;
                    }
                    next[i] = n;
                }
            }
            out.set_attr("branch_from", &std::fs::canonicalize(from).unwrap_or(from.clone()).display().to_string());
            out.set_attr("branch_time", &format!("{t_ck}"));
            out.set_attr("branch_step", &format!("{} (of the original run, time step {dt_original})", saved.step));
            // the original's run file as roemer stored it in its output, else its identity
            out.set_attr("branch_original_run_file", saved.out.attr("run_file").unwrap_or(&original_identity));
            for k in ["version", "git_commit"] {
                if let Some(v) = saved.out.attr(k) {
                    out.set_attr(&format!("branch_original_{k}"), v);
                }
            }
            out.set_attr("branch_observers_continued", &kept.join(", "));
            // the horizons' centres as the original last found them (its observers in the same places)
            if let (Some(v), true) = (saved.out.attr(HORIZON_CENTRES), original.observe.len() == rf.observe.len()) {
                out.set_attr(HORIZON_CENTRES, v);
                // ... and the excised radius (the largest horizon radius the original found)
                if let Some(v) = saved.out.attr(EXCISION_RADIUS) {
                    out.set_attr(EXCISION_RADIUS, v);
                }
            }
            if !same_step {
                out.set_attr("branch_t0", &format!("{t0}"));
            }
            log(&format!(
                "{name}: branched from {} at t = {t_ck}{}; observers continued: [{}]",
                from.display(),
                if same_step { String::new() } else { format!(" (time step {dt_original} → {dt}; steps counted from there)") },
                kept.join(", ")
            ));
        }
        _ => {
            if let Some(saved) = load(&ck_path, &mut ft, &mut |id| same_file(id))? {
                if saved.tracers.len() != tobs.iter().flatten().count() {
                    return Err(format!("{}: the tracer states do not match the observers", ck_path.display()));
                }
                for (tb, v) in tobs.iter_mut().flatten().zip(&saved.tracers) {
                    tb.restore(v)?;
                }
                first = saved.step;
                tracked = saved.tracked;
                next = saved.next;
                horizon_r = saved.horizon_r;
                out = saved.out;
                if let Some(v) = out.attr("branch_t0") {
                    t0 = v.parse().map_err(|_| format!("{}: branch_t0 = {v} is not a number", ck_path.display()))?;
                }
                super::note_resume(&mut out, attrs, t0 + first as f64 * dt);
                log(&format!("{name}: resuming at step {first} (t = {})", t0 + first as f64 * dt));
            }
        }
    }
    // the budget's state at the checkpoint (the run's counters, those of the last row and its rest mass), kept in
    // the output's `fluid_budget_pending`: a resumed run writes the rows of one run straight through
    let (mut bud_last, mut m_last) = (crate::fluid_budget::FluidBudget::default(), None::<f64>);
    if let Some((cur, last, m)) = out.attr(BUDGET_PENDING).and_then(parse_pending) {
        ft.budget = cur;
        bud_last = last;
        m_last = m;
    }
    let steps = ((rf.evolution.t_end - t0) / dt).round() as usize;
    // each horizon observer's centre: its `centre` key (else the grid centre) until it finds a horizon, then the
    // centroid of the horizon it found last, so that the search and the excision follow a black hole that drifts
    // (kept in the output's attribute `horizon_centres`, and so in checkpoints; a checkpoint without it starts
    // from the keys)
    let mut hcen: Vec<[f64; 3]> = rf.observe.iter().map(|o| horizon_centre(o)).collect();
    if let Some(v) = out.attr(HORIZON_CENTRES).and_then(|v| parse_centres(v, rf.observe.len())) {
        hcen = v;
    }
    // the excised region: inside the largest of the horizons last found, about its centroid
    let excision = |hr: &[f64], hcen: &[[f64; 3]]| -> (f64, [f64; 3]) {
        if excision_lapse <= 0.0 {
            return (0.0, centre);
        }
        let mut best = (0.0f64, centre);
        for (i, o) in rf.observe.iter().enumerate() {
            if o.kind == "horizon" && hr[i] > best.0 {
                best = (hr[i], hcen[i]);
            }
        }
        best
    };
    let (mut r_exc, mut c_exc) = excision(&horizon_r, &hcen);
    // a resumed run: the largest radius found so far (kept in the output's `excision_radius`; the horizon may have
    // shrunk since), so that it excises the same sphere as a run straight through
    r_exc = resumed_excision_radius(r_exc, out.attr(EXCISION_RADIUS));
    ft.set_excision(excision_lapse, r_exc, c_exc);
    // on the GPU, the processor objects are brought up to date only when an observer, a tracer step or a
    // checkpoint needs them (or at the end), and D and ρ after every step when the stars are tracked; the steps
    // are the same, so the output is the same bit for bit (the tracers too: they read the state copied back at
    // each of their steps, `TracerObserver::is_step`)
    let mut gpu = match rf.evolution.device.as_str() {
        "gpu" => {
            let make = opts.refined_fluid_gpu.ok_or("[evolution] device = \"gpu\": this program has no GPU stepper for stars on refined levels (use roemer)")?;
            log(&format!("{name}: evolving the stars on the GPU"));
            Some(make(&ft)?)
        }
        _ => None,
    };
    let follow_from = rf.grid.chains_from.or(rf.grid.follow.map(|_| rf.grid.follow_from));
    // the stars' centres are needed by the boxes following them and by the `track` observer
    let tracking = follow_from.is_some() || rf.observe.iter().any(|o| o.kind == "track");
    let start = std::time::Instant::now();
    let mut resets_logged = 0u64;
    let mut strong_logged = 0u64;
    // the paths of the budget already named in the log (a resumed run: those counted before)
    let mut path_logged: Vec<bool> = ft.budget.cells.iter().map(|c| *c > 0).collect();
    let mut zero_logged = ft.budget.zero_fluxes > 0;
    let mut horizon_followed = false;
    let mut ring_on = false;
    let (mut last_write, mut last_ck) = (std::time::Instant::now(), std::time::Instant::now());
    for s in first..=steps {
        let t = t0 + s as f64 * dt;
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
        // the whole state (every box's spacetime, its parent's earlier state, the fluid's conserved and primitive
        // variables) is checked first: a state that is not finite is never written, the last good checkpoint
        // (and the one before it, `.ckpt.prev`) stays, and the check below stops the run
        let ck_due = ck_due && {
            let bad = non_finite_anywhere(&ft);
            if let Some(wh) = &bad {
                log(&format!("{name}: t = {t}: the state is not finite ({wh}): no checkpoint written (the last one is kept)"));
            }
            bad.is_none()
        };
        if ck_due {
            let cur = gpu.as_ref().map_or(ft.budget.clone(), |g| g.budget());
            out.set_attr(BUDGET_PENDING, &pending_text(&cur, &bud_last, m_last));
            save(&ck_path, &identity[0], s, &ft, RunVars { tracked: &tracked, next: &next, horizon_r: &horizon_r, tracers: &tobs }, &out)?;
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
                    for (l, lv) in ft.fluids.iter().enumerate() {
                        for (b, f) in lv.iter().enumerate() {
                            prims.push((l, b, f.at_points(&f.q)));
                            srcs.push(point_source(f));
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
                        .map(|((l, b, q), src)| {
                            let nd = &ft.tree.levels[*l][*b];
                            crate::fields_output::BoxView { level: *l, index: *b, grid: &nd.grid, origin: nd.origin, fluid: Some(q), source: Some(&**src) }
                        })
                        .collect();
                    fobs[i].as_ref().unwrap().observe(&mut out, t, &views)?;
                    continue;
                }
                "horizon" => {
                    let hc = hcen[i];
                    let (l, bi) = match o.integer("level") {
                        Some(k) => {
                            let l = k.clamp(1, ft.tree.levels.len()) - 1;
                            (l, box_at(&ft.tree, l, hc))
                        }
                        None => ft.finest_at(hc),
                    };
                    let nd = &ft.tree.levels[l][bi];
                    let local: [f64; 3] = std::array::from_fn(|a| hc[a] - nd.origin[a]);
                    let hs = HorizonSettings { l_max: key_usize(o, "l_max", 4), n_theta: 2 * key_usize(o, "l_max", 4) + 2, tol: 1e-7, ..Default::default() };
                    let r0 = if horizon_r[i] > 0.0 { horizon_r[i] } else { key_f64(o, "r0", 1.0) };
                    let row = match find_horizon(&nd.grid, local, r0, &hs) {
                        Some(h) => {
                            horizon_r[i] = h.mean_radius;
                            let c = h.centroid();
                            hcen[i] = std::array::from_fn(|a| nd.origin[a] + c[a]);
                            out.set_attr(HORIZON_CENTRES, &hcen.iter().map(|c| format!("{:?} {:?} {:?}", c[0], c[1], c[2])).collect::<Vec<_>>().join("; "));
                            vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, ft.rest_mass_outside(hcen[i], h.mean_radius)]
                        }
                        None => vec![t, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
                    };
                    // a collapse under way (the lapse at the centre below `fast_below_lapse`): the next search
                    // after `fast_every` instead of `every`, so that the horizon is found, and the fluid inside it
                    // excised, soon after it forms
                    let (fast_lapse, fast_every) = horizon_cadence(o, dt);
                    if fast_lapse > 0.0 && ft.lapse_at(hcen[i]) < fast_lapse {
                        next[i] = next[i].min(t + fast_every);
                    }
                    row
                }
                "track" => std::iter::once(t).chain(tracked.iter().flatten().copied()).collect(),
                "waves" => waves_row(o, &ft.tree, t),
                _ => {
                    let m = ft.rest_mass();
                    if budget_obs == Some(i) {
                        let cur = gpu.as_ref().map_or(ft.budget.clone(), |g| g.budget());
                        let d = crate::fluid_budget::interval(&cur, &bud_last);
                        out.push(FLUID_INTERVENTIONS, &crate::fluid_budget::row(t, m, m_last.unwrap_or(m), &d));
                        bud_last = cur;
                        m_last = Some(m);
                    }
                    vec![t, ft.density_at(centre), ft.max_density(), m, ft.lapse_at(centre)]
                }
            };
            out.push(&names[i], &row);
        }
        // a horizon found (or grown) moves the edge of the excised region outwards; never inwards (a later search
        // that finds a smaller horizon or none leaves it: the black hole only grows)
        // once a horizon exists, the finest boxes' last fine steps are kept for the failure snapshot
        if !ring_on && horizon_r.iter().any(|r| *r > 0.0) {
            ring_on = true;
            ft.ring = Some(crate::failure::FailureRing::new(crate::failure::FAILURE_RING_STEPS));
            if let Some(g) = gpu.as_mut() {
                g.set_failure_ring(crate::failure::FAILURE_RING_STEPS);
            }
            log(&format!("{name}: t = {t:.3}: a horizon exists: the finest boxes' last {} fine steps are kept for a failure snapshot", crate::failure::FAILURE_RING_STEPS));
        }
        // (its radius only grows; its centre follows the latest horizon's centroid)
        let (r_new, c_new) = excision(&horizon_r, &hcen);
        if r_new > r_exc || (r_exc > 0.0 && r_new > 0.0 && c_new != c_exc) {
            let moved = (0..3).map(|a| (c_new[a] - c_exc[a]).powi(2)).sum::<f64>().sqrt();
            if r_new > r_exc || moved > 0.05 * r_exc {
                log(&format!(
                    "{name}: t = {t:.3}: the excised region now r < {:.3} about ({:.3}, {:.3}, {:.3}) (the latest horizon); failed recoveries reset within r < {:.3} or where √γ > {}",
                    r_new.max(r_exc),
                    c_new[0],
                    c_new[1],
                    c_new[2],
                    crate::fluid_cells::NEAR_HORIZON * r_new.max(r_exc),
                    crate::fluid_cells::STRONG_FIELD_SQRT_GAMMA
                ));
            }
            r_exc = r_new.max(r_exc);
            c_exc = c_new;
            out.set_attr(EXCISION_RADIUS, &format!("{r_exc:?}"));
            ft.set_excision(excision_lapse, r_exc, c_exc);
            if let Some(g) = gpu.as_mut() {
                g.set_excision(excision_lapse, r_exc, c_exc);
            }
        }
        // failed recoveries in cells under a finer box, reset to the atmosphere (the restriction replaces them)
        let resets = gpu.as_ref().map_or(ft.covered_resets(), |g| g.covered_resets());
        if resets > resets_logged {
            if resets_logged == 0 {
                log(&format!("{name}: t = {t:.3}: a failed recovery in cells covered by a finer box, reset to the atmosphere (the restriction replaces them); counted from here"));
            }
            out.set_attr("covered_resets", &format!("{resets} failed recoveries in covered cells reset to the atmosphere (to t = {t}, counted since the run or its resume started)"));
        }
        let strong = gpu.as_ref().map_or(ft.strong_field_resets(), |g| g.strong_field_resets());
        if strong > strong_logged {
            if strong_logged == 0 {
                let where_ = if r_exc > 0.0 {
                    format!("√γ > {} or r < {:.3}, 1.2 horizon radii", crate::fluid_cells::STRONG_FIELD_SQRT_GAMMA, crate::fluid_cells::NEAR_HORIZON * r_exc)
                } else {
                    format!("√γ > {}; no horizon yet", crate::fluid_cells::STRONG_FIELD_SQRT_GAMMA)
                };
                log(&format!("{name}: t = {t:.3}: a failed recovery in the strong field ({where_}), reset to the atmosphere; counted from here"));
            }
            out.set_attr("strong_field_resets", &format!("{strong} failed recoveries in the strong field (√γ > {}, or within {} horizon radii) reset to the atmosphere (to t = {t}, counted since the run or its resume started)", crate::fluid_cells::STRONG_FIELD_SQRT_GAMMA, crate::fluid_cells::NEAR_HORIZON));
        }
        strong_logged = strong;
        if s % 10 == 0 {
            let mut note = if resets > 0 { format!(", {resets} covered cells reset") } else { String::new() };
            if strong > 0 {
                note += &format!(", {strong} strong-field cells reset");
            }
            log(&format!("{name}: t = {t:.3} / {} ({:.0} s{note})", rf.evolution.t_end, start.elapsed().as_secs_f64()));
        }
        resets_logged = resets;
        let finite = !fresh
            || ft.tree.levels.iter().flatten().all(|nd| nd.grid.raw().iter().all(|v| v.is_finite())) && ft.fluids.iter().flatten().all(|f| f.u.iter().flatten().all(|v| v.is_finite()));
        if !finite {
            let wh = first_non_finite(&ft);
            let ring = match gpu.as_mut() {
                Some(g) => g.failure_ring().unwrap_or_default(),
                None => ft.ring.as_ref().map_or(Vec::new(), |r| r.entries.iter().cloned().collect()),
            };
            failure_snapshot(out_dir, name, t, &wh, &ft, &ring, &mut out, &mut log);
            out.set_attr("result", &format!("non-finite state at t = {t}: {wh}"));
            out.write(&path)?;
            return Err(format!("non-finite state at t = {t}: {wh}"));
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
                // the state where the step stopped (on the GPU downloaded; boxes stepped part of the way)
                let ring = match gpu.as_mut() {
                    Some(g) => {
                        if let Err(d) = g.download_into(&mut ft) {
                            log(&format!("{name}: the state at the failure could not be downloaded: {d}"));
                        }
                        g.failure_ring().unwrap_or_default()
                    }
                    None => ft.ring.as_ref().map_or(Vec::new(), |r| r.entries.iter().cloned().collect()),
                };
                failure_snapshot(out_dir, name, t, &e, &ft, &ring, &mut out, &mut log);
                let fin = gpu.as_ref().map_or_else(|| ft.budget.clone(), |g| g.budget());
                out.set_attr(FLUID_INTERVENTIONS, &fin.summary());
                log(&format!("{name}: rest-mass budget to t = {t}: {}", fin.summary()));
                out.set_attr("result", &format!("failed at t = {t}: {e}"));
                out.write(&path)?;
                return Err(format!("t = {t}: {e}"));
            }
            if let Some(n) = gpu.as_mut().and_then(|g| g.take_note()) {
                log(&format!("{name}: t = {t:.3}: {n}"));
                out.set_attr("failure_ring", &format!("{n} (t = {t})"));
            }
            // the budget's paths, each named in the log the first time it acts (fluid_budget)
            let cur = gpu.as_ref().map_or_else(|| ft.budget.clone(), |g| g.budget());
            for p in crate::fluid_budget::Path::ALL {
                let k = p as usize;
                if !path_logged[k] && cur.cells[k] > 0 {
                    path_logged[k] = true;
                    log(&format!("{name}: t = {t:.3}: first {} ({} cells, rest mass {:+.3e}); counted in {FLUID_INTERVENTIONS}", p.describe(), cur.cells[k], cur.mass[k]));
                }
            }
            if !zero_logged && cur.zero_fluxes > 0 {
                zero_logged = true;
                let at = cur.first_zero_flux.map_or(String::new(), |f| format!(" at ({:.3}, {:.3}, {:.3})", f[1], f[2], f[3]));
                log(&format!("{name}: t = {t:.3}: first face flux set to zero (not finite){at}; counted in {FLUID_INTERVENTIONS}"));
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
            let t_now = t0 + (s + 1) as f64 * dt;
            if let Some(from) = follow_from {
                // once a horizon exists the boxes follow its centroid (of the largest horizon last found, the excision's
                // centre) instead of the centre of rest mass of the matter left (review 1.12): the star nearest to it
                // is replaced by it
                let horizon = (0..rf.observe.len()).filter(|&i| rf.observe[i].kind == "horizon" && horizon_r[i] > 0.0).max_by(|&a, &b| horizon_r[a].total_cmp(&horizon_r[b])).map(|i| hcen[i]);
                let targets = follow_targets(&tracked, horizon);
                if horizon.is_some() && !horizon_followed {
                    horizon_followed = true;
                    log(&format!("{name}: t = {t_now:.3}: the finest boxes follow the horizon's centroid from here"));
                }
                let target = match (rf.grid.chains_from, rf.grid.follow, horizon) {
                    (Some(_), _, _) => FollowTarget::Punctures(&targets),
                    (None, _, Some(c)) => FollowTarget::Point(c),
                    (None, Some(crate::runfile::Follow::Puncture(k)), None) => FollowTarget::Point(targets[k - 1]),
                    _ => {
                        let k = targets.len() as f64;
                        FollowTarget::Point(std::array::from_fn(|a| targets.iter().map(|p| p[a]).sum::<f64>() / k))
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
    let fin = gpu.as_ref().map_or_else(|| ft.budget.clone(), |g| g.budget());
    out.set_attr(FLUID_INTERVENTIONS, &fin.summary());
    log(&format!("{name}: rest-mass budget to t = {}: {}", rf.evolution.t_end, fin.summary()));
    out.set_attr("result", &format!("completed to t = {}", rf.evolution.t_end));
    out.write(&path)?;
    super::remove_checkpoints(&ck_path);
    log(&format!("== {name}: completed in {:.0} s, {}", start.elapsed().as_secs_f64(), path.display()));
    Ok(())
}

#[cfg(test)]
mod tests;

/// The positions the boxes follow: the stars' tracked centres, the one nearest to the horizon's centroid replaced by
/// it once a horizon exists (`horizon`; review 1.12: after a collapse the centre of rest mass is that of the debris).
fn follow_targets(tracked: &[[f64; 3]], horizon: Option<[f64; 3]>) -> Vec<[f64; 3]> {
    let mut v = tracked.to_vec();
    if let Some(c) = horizon {
        let d = |p: &[f64; 3]| (0..3).map(|a| (p[a] - c[a]).powi(2)).sum::<f64>();
        if let Some(near) = (0..v.len()).min_by(|&a, &b| d(&v[a]).total_cmp(&d(&v[b]))) {
            v[near] = c;
        }
    }
    v
}

/// The series of the rest-mass budget ([`crate::fluid_budget`]), and at the end the attribute with its summary.
const FLUID_INTERVENTIONS: &str = "fluid_interventions";

/// The output attribute with the budget's state at a checkpoint: the run's counters, those of the last row and the
/// last row's rest mass (`{bits}`, so that a resumed run reads back the same bits). Older checkpoints lack it: their
/// runs count from the resume.
const BUDGET_PENDING: &str = "fluid_budget_pending";

fn pending_text(cur: &crate::fluid_budget::FluidBudget, last: &crate::fluid_budget::FluidBudget, m_last: Option<f64>) -> String {
    format!("{} | {} | {}", cur.to_text(), last.to_text(), m_last.map_or("-".to_string(), |m| m.to_bits().to_string()))
}

fn parse_pending(v: &str) -> Option<(crate::fluid_budget::FluidBudget, crate::fluid_budget::FluidBudget, Option<f64>)> {
    let p: Vec<&str> = v.split('|').map(str::trim).collect();
    if p.len() != 3 {
        return None;
    }
    let m = match p[2] {
        "-" => None,
        b => Some(f64::from_bits(b.parse().ok()?)),
    };
    Some((crate::fluid_budget::FluidBudget::parse(p[0])?, crate::fluid_budget::FluidBudget::parse(p[1])?, m))
}

/// The output attribute with each observer's horizon centre ("x y z; x y z; …", one per observer, `{:?}` so that a
/// resumed run reads back the same bits).
const HORIZON_CENTRES: &str = "horizon_centres";

/// The output attribute with the excised region's radius, the largest horizon radius found so far (`{:?}`, so
/// that a resumed run reads back the same bits). Checkpoints written before 0.9 lack it: they resume from the
/// last radius found, as before.
const EXCISION_RADIUS: &str = "excision_radius";

/// The excised radius of a resumed run: the largest of `from_horizons` (the horizons last found) and the radius
/// kept in [`EXCISION_RADIUS`] (`kept`); `from_horizons` alone when no horizon has been found (or the excision is
/// off) or nothing readable was kept.
fn resumed_excision_radius(from_horizons: f64, kept: Option<&str>) -> f64 {
    match kept.and_then(|v| v.parse::<f64>().ok()) {
        Some(r) if from_horizons > 0.0 && r.is_finite() => from_horizons.max(r),
        _ => from_horizons,
    }
}

/// Where the state of `ft` is not finite, if anywhere: [`first_non_finite`]'s spacetime and conserved variables,
/// and also the parents' earlier states and the primitive variables (all of which a checkpoint holds).
fn non_finite_anywhere(ft: &FluidTree) -> Option<String> {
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
fn parse_centres(v: &str, n: usize) -> Option<Vec<[f64; 3]>> {
    let c: Vec<[f64; 3]> = v
        .split(';')
        .map(|p| {
            let x: Vec<f64> = p.split_whitespace().filter_map(|w| w.parse().ok()).collect();
            (x.len() == 3).then(|| [x[0], x[1], x[2]])
        })
        .collect::<Option<_>>()?;
    (c.len() == n).then_some(c)
}

/// The failure snapshot ([`crate::failure::snapshot_failure`]) of a run that stopped at `t` with `message`; its
/// file is named in the output's `failure_snapshot` attribute. A snapshot that cannot be written is logged, not an
/// error (the failure is reported either way).
#[allow(clippy::too_many_arguments)]
fn failure_snapshot(out_dir: &Path, name: &str, t: f64, message: &str, ft: &FluidTree, ring: &[crate::failure::BoxState], out: &mut RunOutput, log: &mut impl FnMut(&str)) {
    match crate::failure::snapshot_failure(out_dir, name, t, message, ft, ring, &mut |l| log(l)) {
        Ok(Some(p)) => out.set_attr("failure_snapshot", &p.display().to_string()),
        Ok(None) => log(&format!("{name}: no box named by the failure and none non-finite: no failure snapshot")),
        Err(e) => log(&format!("{name}: the failure snapshot could not be written: {e}")),
    }
}

/// Where the state is first not finite (for the message of a stopped run): the box, the spacetime's point and
/// field (with the lapse there) or the fluid's cell, its position and radius from the origin.
fn first_non_finite(ft: &FluidTree) -> String {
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
                let alpha = raw[p * stride + crate::z4c::Z_ALPHA];
                return format!("spacetime of box ({l}, {i}), field {f} at ({:.3}, {:.3}, {:.3}), r = {r:.3}, lapse {alpha:.4}; {bad} points not finite in that box", x[0], x[1], x[2]);
            }
        }
    }
    for (l, level) in ft.fluids.iter().enumerate() {
        for (i, f) in level.iter().enumerate() {
            if let Some(p) = f.u.iter().position(|v| v.iter().any(|w| !w.is_finite())) {
                let x = f.centre_of(p);
                let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
                let bad = f.u.iter().filter(|v| v.iter().any(|w| !w.is_finite())).count();
                return format!("fluid of box ({l}, {i}) at ({:.3}, {:.3}, {:.3}), r = {r:.3}, lapse {:.4}, sqrt(gamma) {:.4}; {bad} cells not finite in that box", x[0], x[1], x[2], f.lapse(p), f.sqrt_gamma(p));
            }
        }
    }
    "nowhere (finite again)".into()
}
