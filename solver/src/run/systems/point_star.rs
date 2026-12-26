//! `PointStar`: a star on one level (the vertex-centred fluid, [`crate::hydro::fluid3d::FluidZ4c`]; a polytropic TOV star,
//! an XCTS star or imported LORENE data), coupled to Z4c or on the fixed spacetime (`[evolution] cowling = true`),
//! on the processor or through a GPU [`StarStepper`].
//!
//! Observers: `constraints` (with the fluid as the source), `adm`, `fluid` (t, ρ_c, ρ_max, rest mass, α_c),
//! `horizon` (about the centre, from the last radius found; with the rest mass outside), `fields`, `tracers`.
//! Controller: [`ExcisionLastFound`] (the fluid is excised inside the largest of the horizons *last found*, which can
//! shrink; the refined runs keep the largest ever, a difference kept as it was).
//!
//! Checkpoint sections: `grid.fields`, `fluid.u`, `fluid.q`; `observer/<i>/<kind>`: `next, horizon radius`, then a
//! tracer observer's state (the layout of NRCKFL01, read by [`crate::run::checkpoint::legacy`]).

use crate::run::checkpoint::{Checkpoint, Section};
use crate::hydro::fluid3d::FluidZ4c;
use crate::analysis::horizon::HorizonSettings;
use crate::run::controller::Controller;
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::run::masses::Mass;
use crate::run::horizon_search::{find, report, Before, Place};
use crate::run::observer::{ObserveCx, Observer, ObserverSlot, SlotLayout};
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::Env;
use crate::run::runfile::{InitialDataSpec, ObserveSpec, RunFile};
use crate::run::runner::{key_f64, key_usize, Backend, StarStepper};
use crate::initial_data::punctures::InitialLapse;
use crate::spacetime::z4c_grid::Z4cGrid;
use crate::spacetime::chi_floor::FloorCount;
use crate::spacetime::damping::{DampingLimit, DampingLoad};
use std::path::Path;

/// The system.
pub struct PointStar {
    pub fz: FluidZ4c,
    gpu: Option<Box<dyn StarStepper>>,
    make_gpu: Option<(std::sync::Arc<dyn Backend>, RunFile)>,
    cowling: bool,
    first: usize,
    /// The grid's half-width and the centre point's index (for the observers).
    pub half: f64,
    pub centre: usize,
    excision_lapse: f64,
    name: String,
}

impl PointStar {
    /// Set the radius of the excised region (on the GPU too).
    pub fn set_excision_radius(&mut self, r: f64) {
        self.fz.fluid.excision_radius = r;
        if let Some(g) = self.gpu.as_mut() {
            g.set_excision_radius(r);
        }
    }
}

fn to5(v: &[f64]) -> Vec<[f64; 5]> {
    v.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect()
}

impl System for PointStar {
    fn kind(&self) -> SystemKind {
        SystemKind::PointStar
    }
    fn policy(&self) -> Policy {
        Policy { nan_at_checkpoint: NanAtCheckpoint::Skip, progress: Progress::Runner(10), timing: false, scan_observers: false, finish: true, closing_lines: true }
    }
    fn on_device(&self) -> bool {
        self.gpu.is_some()
    }
    fn start(&mut self, env: &mut Env) -> Result<(), String> {
        self.first = env.clock.first;
        // on the GPU, the processor objects are brought up to date only when an observer or a checkpoint needs them
        // (or at the end); the steps are the same, so the output is the same bit for bit
        if let Some((b, rf)) = self.make_gpu.take() {
            env.log(&format!("{}: evolving the star on the GPU", self.name));
            let mut g = b.star(&self.fz, &rf)?;
            g.set_excision_radius(self.fz.fluid.excision_radius);
            self.gpu = Some(g);
        }
        Ok(())
    }
    fn sync(&mut self, s: usize, fresh: bool, _need: Need) -> Result<(), String> {
        if let Some(g) = self.gpu.as_mut()
            && fresh
            && s > self.first
        {
            g.download_into(&mut self.fz)?;
        }
        Ok(())
    }
    fn quick_finite(&self) -> bool {
        self.fz.grid.raw().iter().all(|v| v.is_finite()) && self.fz.fluid.u.iter().flatten().all(|v| v.is_finite())
    }
    fn damping_load(&self, dt: f64) -> Option<DampingLoad> {
        let damping = if self.cowling { return None } else { self.fz.params.damping };
        DampingLoad::of(damping, dt, DampingLimit::Rk3, || self.fz.grid.largest_lapse())
    }
    fn chi_floor(&self) -> Option<FloorCount> {
        Some(self.fz.grid.chi_floor())
    }
    fn non_finite(&self) -> Option<String> {
        let ok = self.fz.grid.raw().iter().all(|v| v.is_finite()) && self.fz.fluid.u.iter().chain(&self.fz.fluid.q).flatten().all(|v| v.is_finite());
        (!ok).then(String::new)
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        Ok(vec![
            Section::f64("grid.fields", 1, self.fz.grid.raw().to_vec()),
            Section::f64("fluid.u", 1, self.fz.fluid.u.iter().flatten().copied().collect()),
            Section::f64("fluid.q", 1, self.fz.fluid.q.iter().flatten().copied().collect()),
        ])
    }
    fn restore(&mut self, ck: &Checkpoint, _mode: Restore) -> crate::Result<()> {
        let get = |n: &str| ck.section(n).and_then(|s| s.as_f64()).ok_or(format!("checkpoint: no section {n}"));
        let raw = get("grid.fields")?;
        if raw.len() != self.fz.grid.raw().len() {
            return Err("checkpoint: grid sizes differ".into());
        }
        let (u, q) = (get("fluid.u")?, get("fluid.q")?);
        if u.len() != 5 * self.fz.fluid.u.len() || q.len() != 5 * self.fz.fluid.q.len() {
            return Err("checkpoint: the fluid's size differs".into());
        }
        self.fz.grid.raw_mut().copy_from_slice(raw);
        self.fz.fluid.u = to5(u);
        self.fz.fluid.q = to5(q);
        Ok(())
    }
    fn view(&self) -> SystemView<'_> {
        SystemView::Star(self)
    }
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure> {
        let (t, dt) = (env.t, env.clock.dt);
        let r = match self.gpu.as_mut() {
            Some(g) => g.step(dt),
            None if self.cowling => self.fz.fluid.step(dt).map_err(crate::Error::from),
            None => self.fz.step(dt).map_err(crate::Error::from),
        };
        if let Err(e) = r {
            let result = format!("failed at t = {t}: {e}");
            return Err(StepFailure::recorded(e.or_kind(crate::Error::numerics).prefixed(format!("t = {t}")), result));
        }
        // the first step in which the excision acted: logged once, and kept as an attribute (which also travels in
        // the checkpoint, so a resumed run does not report it again)
        if env.out.attr("fluid_excision").is_none() && self.gpu.as_ref().map_or(self.fz.fluid.excised, |g| g.excised()) {
            let note = format!("fluid held at the atmosphere where α < {} inside the apparent horizon (r < {:.3}; there also where its recovery fails), from t = {t}", self.excision_lapse, self.fz.fluid.excision_radius);
            env.log(&format!("{}: {note}", self.name));
            env.out.set_attr("fluid_excision", &note);
        }
        Ok(())
    }
}

fn star_of<'a>(cx: &ObserveCx<'a>) -> &'a PointStar {
    match cx.view {
        SystemView::Star(v) => v,
        _ => unreachable!("a star observer on another system"),
    }
}

/// An observer of a star on one level.
struct StarObserver {
    spec: ObserveSpec,
    fields: Option<crate::analysis::fields_output::FieldsObserver>,
}

impl Observer for StarObserver {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let v = star_of(cx);
        let (o, fz, t, hw) = (&self.spec, &v.fz, cx.t, v.half);
        Ok(Some(match o.kind.as_str() {
            "constraints" => {
                // with the fluid's E = (τ + D)/√γ and S_i/√γ as the source (the vacuum constraints would report the
                // matter itself inside the star)
                let (n, u) = (fz.grid.n(), &fz.fluid.u);
                let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                    let w = u[(ix * n + iy) * n + iz];
                    ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                };
                let cs = fz.grid.constraints_in_shell_with([0.0; 3], key_f64(o, "r_in", 0.0), key_f64(o, "r_out", 0.8 * hw), Some(&src));
                vec![t, cs.hamiltonian_rms, cs.momentum_rms]
            }
            "adm" => {
                let (rad, nt) = (crate::run::runner::reach::adm_radius(o, hw, fz.grid.h()), crate::run::wave_marks::adm_rings(cx, o));
                vec![t, fz.grid.adm_mass(rad, nt), fz.grid.adm_angular_momentum_z(rad, nt)]
            }
            "fields" => {
                // the fluid's E = (τ + D)/√γ and S_i/√γ as the constraints' source, as for `constraints`
                let (n, u) = (fz.grid.n(), &fz.fluid.u);
                let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                    let w = u[(ix * n + iy) * n + iz];
                    ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                };
                let view = crate::analysis::fields_output::BoxView { level: 0, index: 0, grid: &fz.grid, origin: [0.0; 3], fluid: Some(&fz.fluid.q), source: Some(&src), rad: None, magnetic: None };
                self.fields.as_ref().expect("a fields observer").observe(cx.out, t, &[view])?;
                return Ok(None);
            }
            "horizon" => {
                // an apparent horizon about the centre (a collapse): searched from the last one found, else from
                // r0; with the rest mass outside the mean radius
                let i = cx.index;
                let hs = HorizonSettings { l_max: key_usize(o, "l_max", 4), n_theta: 2 * key_usize(o, "l_max", 4) + 2, tol: 1e-7, ..Default::default() };
                let hr = cx.shared.horizon_r[i];
                let r0 = if hr > 0.0 { hr } else { key_f64(o, "r0", 1.0) };
                let only = [Place { level: 0, origin: [0.0; 3], grid: &fz.grid }];
                let before = Before::of(cx, hr, None);
                let found = find(&only[0], [0.0; 3], (r0, key_f64(o, "r0", 1.0)), &before, &hs);
                if let Err(why) = found {
                    report(cx, &only, why, &before, r0, false, |_| None);
                }
                match found.ok() {
                    Some(h) => {
                        look_at(cx, &h, &ReadFrom { level: 1, finest: 1, spacing: fz.grid.h() });
                        cx.shared.horizon_r[i] = h.mean_radius;
                        vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, fz.fluid.rest_mass_outside(h.mean_radius)]
                    }
                    None => vec![t, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
                }
            }
            _ => {
                let c = v.centre;
                let rho_max = fz.fluid.q.iter().fold(0.0f64, |m, q| m.max(q[0]));
                vec![t, fz.fluid.central_density(), rho_max, fz.fluid.rest_mass(), fz.grid.get(c, c, c, crate::spacetime::z4c::Z_ALPHA)]
            }
        }))
    }
}

/// Tracers on the fluid ([`crate::hydro::tracers`]): integrated at their own steps, rows at their outputs.
pub struct Tracers(pub crate::hydro::tracers::TracerObserver);

impl Tracers {
    /// The tracers' step on a fluid field.
    pub fn step_on(&mut self, field: &dyn crate::hydro::tracers::FluidField, next: &mut f64, every: f64, cx: &mut ObserveCx) -> Result<bool, String> {
        self.0.at_step(field, cx.s, cx.t, next, every, cx.out)?;
        Ok(false)
    }
}

impl Observer for Tracers {
    fn is_due(&self, next: f64, t: f64, s: usize) -> bool {
        // tracers read the state at every one of their steps (copied back from the GPU as for any observer, so
        // that their histories equal the processor run's bit for bit)
        t + 1e-9 >= next || self.0.is_step(s)
    }
    fn observe(&mut self, _cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        unreachable!("tracers step through at_step")
    }
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        match cx.view {
            SystemView::Star(v) => {
                let field = crate::hydro::tracers::PointFluid { grid: &v.fz.grid, fluid: &v.fz.fluid };
                self.step_on(&field, next, every, cx).map_err(Into::into)
            }
            SystemView::FluidTree(v) => {
                let ft = &v.ft;
                self.step_on(ft, next, every, cx).map_err(Into::into)
            }
            _ => unreachable!("tracers ride on a fluid"),
        }
    }
    fn on_branch_kept(&mut self, out: &mut crate::run::output::RunOutput) {
        // (a branch's output is new: the tracers' series are declared again)
        self.0.declare(out);
    }
    fn save(&self) -> Vec<f64> {
        self.0.to_f64s()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.0.restore(v).map_err(Into::into)
    }
}

/// The excised region: inside the largest of the horizons last found (restored on a resume); none when the
/// excision is turned off. (The refined runs keep the largest radius ever found: see
/// [`super::fluid_tree::ExcisionLargest`]; the two behaviours are kept as they were.)
pub struct ExcisionLastFound {
    pub excision_lapse: f64,
}

impl ExcisionLastFound {
    fn radius(&self, r: &[f64]) -> f64 {
        if self.excision_lapse > 0.0 { r.iter().fold(0.0f64, |m, &x| m.max(x)) } else { 0.0 }
    }
}

impl Controller<PointStar> for ExcisionLastFound {
    fn name(&self) -> &'static str {
        "excision"
    }
    fn start(&mut self, sys: &mut PointStar, env: &mut Env) -> Result<(), String> {
        sys.set_excision_radius(self.radius(&env.shared.horizon_r));
        Ok(())
    }
    fn after_observe(&mut self, sys: &mut PointStar, env: &mut Env) -> Result<(), StepFailure> {
        // a horizon found (or grown) moves the edge of the excised region
        let r = self.radius(&env.shared.horizon_r);
        if r != sys.fz.fluid.excision_radius {
            sys.set_excision_radius(r);
        }
        Ok(())
    }
}

/// The mass of the star of `rf`, set up for it ([`crate::run::runner::initial_masses`]).
pub(crate) fn masses(rf: &RunFile, reg: &crate::run::registry::Registry) -> Result<Vec<Mass>, String> {
    build(rf, "", reg, &mut |_| ()).map(|b| vec![b.3])
}

/// Build the star of `rf` (one level): the processor objects, the `star` attribute's text, the grid's half-width, the mass.
fn build(rf: &RunFile, name: &str, reg: &crate::run::registry::Registry, log: &mut dyn FnMut(&str)) -> Result<(FluidZ4c, String, f64, Mass), String> {
    use crate::hydro::fluid3d::{Fluid3d, Tov};
    let (k, rho_c, rho_atm, pressure_factor, velocity, xcts) = match &rf.initial_data {
        InitialDataSpec::Tov { k, rho_c, rho_atm, pressure_factor, velocity, .. } => (*k, *rho_c, *rho_atm, *pressure_factor, *velocity, None),
        InitialDataSpec::Xcts(x) => {
            let st = x.star.as_ref().expect("a star");
            (st.k, st.rho_c, st.rho_atm, 1.0, 0.0, Some(x))
        }
        // imported data (roadmap 5g; FUKA's 0.10): the data set's two stars replace the TOV star below (K and ρ_c
        // set from the data set once it is read: the TOV star of the same polytrope and the largest density, unused)
        _ => match rf.initial_data.imported() {
            Some(spec) => (0.0, 0.0, spec.rho_atm, 1.0, 0.0, None),
            None => unreachable!(),
        },
    };
    let (lorene, imported_eos) = match rf.initial_data.imported() {
        Some(spec) => {
            let (d, eos) = crate::initial_data::lorene::LoreneData::load(&spec)?;
            (Some((spec, d)), Some(eos))
        }
        None => (None, None),
    };
    // the equation of state: the run file's, or for imported data LORENE's polytrope (a Γ-law gas) or the run
    // file's for FUKA's (checked against the data)
    let (eos, k, rho_c) = match (&lorene, imported_eos) {
        (Some((_, d)), Some(eos)) => (eos, if d.info.k.is_finite() { d.info.k } else { d.central_k(eos.gamma_arg()) }, d.rho_max()),
        _ => (rf.initial_data.fluid_eos().expect("a star"), k, rho_c),
    };
    for o in &rf.observe {
        let ext = reg.observer_entry(&o.kind).is_some_and(|e| e.build.is_some());
        if !ext && !["constraints", "adm", "fluid", "horizon", "fields", "tracers"].contains(&o.kind.as_str()) {
            return Err(format!("observer '{}' is not available for a star (constraints, adm, fluid, horizon, fields, tracers)", o.kind));
        }
    }
    crate::run::runner::validate_in(rf, reg).map_err(|e| e.or_kind(crate::Error::run_file))?;
    let g = &rf.grid;
    let tov = Tov::solve_eos(&eos, k, rho_c);
    let half = (g.points - 1) as f64 / 2.0 * g.spacing;
    if let Some((_, d)) = &lorene {
        if half < d.half_width_needed() {
            return Err(format!("[grid] half-width {half:.2} does not hold the two stars with a margin: use at least {:.2}", d.half_width_needed()));
        }
    } else if half < 1.2 * tov.radius_isotropic {
        return Err(format!("[grid] half-width {half:.2} does not hold the star (isotropic radius {:.2}) with a margin: use at least {:.2}", tov.radius_isotropic, 1.2 * tov.radius_isotropic));
    }
    let mut grid = Z4cGrid::new(g.points, g.spacing, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
    grid.set_radpower(rf.evolution.outer_edge.radpower());
    let mut solved = None;
    match xcts {
        None if lorene.is_some() => {
            let (spec, d) = lorene.as_ref().unwrap();
            let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
            crate::run::runner::fill_lorene(&mut grid, [0.0; 3], d, spec, lapse)?;
        }
        None => grid.fill_from_adm(|x| tov.at(x).0),
        Some(spec) => {
            let sol = crate::run::runner::solve_xcts_star(spec, &tov, g.points, g.spacing)?;
            let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
            grid.fill_from_adm(sol.adm(crate::run::runner::xcts_gauge(spec, lapse)));
            solved = Some(format!("XCTS equations about the TOV star's matter ({} Newton steps, residual {:.1e})", sol.newton_iterations, sol.residual));
        }
    }
    // a pressure factor other than 1 perturbs the star (the metric stays that of the equilibrium); exactly 1
    // leaves the data untouched
    let fluid = Fluid3d::new(&grid, rf.evolution.fluid_options(eos, rho_atm), |x| {
        if let Some((_, d)) = &lorene {
            return d.primitive(x);
        }
        let mut q = tov.at(x).1;
        if pressure_factor != 1.0 {
            q[4] *= pressure_factor;
        }
        // a radial velocity a·r/R inside the star: v^i = a x^i / R
        if velocity != 0.0 && q[0] > rho_atm {
            let rb = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            if rb < tov.radius_isotropic {
                for d in 0..3 {
                    q[1 + d] = velocity * x[d] / tov.radius_isotropic;
                }
            }
        }
        q
    });
    let mut fz = FluidZ4c { grid, fluid, params: rf.gauge.params, eps_ko: rf.evolution.dissipation };
    // hydro-excision inside a black hole formed by collapse (fluid3d::DEFAULT_EXCISION_LAPSE): where the lapse is
    // below the threshold inside the apparent horizon, once a horizon observer has found one
    fz.fluid.excision_lapse = rf.evolution.fluid_excision_lapse.unwrap_or(crate::hydro::fluid3d::DEFAULT_EXCISION_LAPSE);
    let star_note = match &lorene {
        Some((_, d)) => {
            // the imported stars on the grid against the data set's own masses (roadmap 5g)
            let (m_b, r_m) = (fz.fluid.rest_mass(), 0.9 * half);
            let m_adm = crate::initial_data::lorene::adm_mass_conformally_flat(&fz.grid, r_m, 24);
            let note = format!(
                "{}; on this grid: baryon mass {m_b:.5} (data set {:.5}), ADM mass {m_adm:.5} (conformally flat, r = {r_m:.2}; data set {:.5}); {}",
                d.describe(),
                d.info.baryon_masses[0] + d.info.baryon_masses[1],
                d.info.adm_mass,
                if rf.evolution.cowling { "Cowling" } else { "coupled to Z4c" }
            );
            log(&format!("{name}: {note}"));
            Some(note)
        }
        None => None,
    };
    let star = star_note.unwrap_or_else(|| {
        format!(
            "TOV {}, rho_c = {rho_c}: M = {:.6}, R = {:.4} (areal), {}{}",
            tov.describe_eos(),
            tov.mass,
            tov.radius,
            if rf.evolution.cowling { "Cowling" } else { "coupled to Z4c" },
            if xcts.is_some() { ", spacetime from an XCTS solve" } else { "" }
        )
    });
    let mass = match &lorene {
        Some((_, d)) => crate::run::masses::imported(d, fz.fluid.rest_mass()),
        None => crate::run::masses::star_on_one_level(&tov, &fz.fluid, solved),
    };
    Ok((fz, star, half, mass))
}

/// The observers of a star on one level, with their series declared in `out` (the 3D output's first; the tracers'
/// when they are placed, at the first step).
pub fn observers(rf: &RunFile, name: &str, out_dir: &Path, out: &mut crate::run::output::RunOutput, ext: Vec<Option<crate::run::registry::BuiltObserver>>) -> Result<Vec<ObserverSlot<'static>>, String> {
    let names = crate::run::observer::series_names(&rf.observe);
    let mut ext = if ext.is_empty() { rf.observe.iter().map(|_| None).collect() } else { ext };
    let fobs: Vec<Option<crate::analysis::fields_output::FieldsObserver>> = rf
        .observe
        .iter()
        .zip(&names)
        .map(|(o, n)| (o.kind == "fields").then(|| crate::analysis::fields_output::FieldsObserver::new(o, n, name, out_dir, 1, true, [0.0; 3])).transpose())
        .collect::<Result<_, _>>()?;
    for f in fobs.iter().flatten() {
        f.declare(out);
    }
    let tobs = crate::hydro::tracers::observers(&rf.observe, &names, rf.evolution.courant * rf.grid.spacing)?;
    for ((o, n), x) in rf.observe.iter().zip(&names).zip(&ext) {
        if o.kind == "fields" || o.kind == "tracers" {
            continue;
        }
        if let Some(b) = x {
            out.declare(n, &b.columns.iter().map(|c| c.as_str()).collect::<Vec<_>>());
            continue;
        }
        let cols: &[&str] = match o.kind.as_str() {
            "constraints" => &["t", "H_rms", "M_rms"],
            "adm" => &["t", "M_ADM", "J_z"],
            "horizon" => &["t", "M_irr", "mean_radius", "residual", "rest_mass_outside"],
            _ => &["t", "rho_c", "rho_max", "rest_mass", "alpha_c"],
        };
        out.declare(n, cols);
    }
    Ok(rf
        .observe
        .iter()
        .zip(names)
        .zip(fobs.into_iter().zip(tobs))
        .zip(ext.iter_mut())
        .map(|(((o, series), (fields, tracers)), x)| {
            let obs: Box<dyn Observer> = match (x.take(), tracers) {
                (Some(b), _) => b.observer,
                (None, Some(tb)) => Box::new(Tracers(tb)),
                (None, None) => Box::new(StarObserver { spec: o.clone(), fields }),
            };
            ObserverSlot { kind: o.kind.clone(), series, every: o.every, next: 0.0, layout: SlotLayout::NextRadius, obs }
        })
        .collect())
}

/// Run the star on one level of `rf` (the one-level fluid branch of [`crate::run::runner::run_with`]).
pub fn run(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &crate::run::runner::RunOptions, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
    use crate::error::ResultExt;
    use crate::run::resume;
    use crate::run::{CkSpec, Clock, DriveSpec};
    let reg = opts.pieces();
    let (fz, star, half, mass) = build(rf, name, reg, log).or_kind(crate::Error::initial_data)?;
    std::fs::create_dir_all(out_dir).map_err(|e| crate::Error::io(out_dir.display(), &e))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| crate::Error::checkpoint(format!("{}: {e}", ck_dir.display())))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = crate::run::checkpoint::identity::Identity::of(rf)?;
    let mut out = crate::run::output::RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    crate::analysis::psi4::note_vectors(rf, &mut out);
    out.set_attr("star", &star);
    let ext = reg.ext_observers(rf, SystemKind::PointStar, name, out_dir, None).or_kind(crate::Error::run_file)?;
    let mut slots = observers(rf, name, out_dir, &mut out, ext)?;
    let excision_lapse = fz.fluid.excision_lapse;
    let mut sys = PointStar { centre: (rf.grid.points - 1) / 2, fz, gpu: None, make_gpu: None, cowling: rf.evolution.cowling, first: 0, half, excision_lapse, name: name.to_string() };
    let mut ctrls: Vec<Box<dyn Controller<PointStar>>> = vec![Box::new(ExcisionLastFound { excision_lapse })];
    let dt = rf.evolution.courant * rf.grid.spacing;
    let steps = (rf.evolution.t_end / dt).round() as usize;
    let mut env = Env::new(name, Some(out_dir.to_path_buf()), Clock { t0: 0.0, dt, first: 0, steps }, log);
    env.out = out;
    env.shared.horizon_r = vec![0.0; rf.observe.len()];
    let mut lineage = resume::started(attrs);
    let own = ck_path.exists() || crate::run::checkpoint::prev_path(&ck_path).exists();
    match (own, &opts.branch_from) {
        (false, Some(from)) => {
            // a branch (`roemer run --from`): the steps count from the checkpoint's time when the time step differs
            let (t0, first, l) = resume::branch(SystemKind::PointStar, rf, from, &identity, &mut sys, &mut slots, &mut ctrls, &mut env, attrs)?;
            env.clock = Clock { t0, dt, first, steps: ((rf.evolution.t_end - t0) / dt).round() as usize };
            lineage = l;
        }
        _ => {
            if let Some(op) = resume::open(&ck_path, Some(rf), true, env.logger())? {
                op.check_system(SystemKind::PointStar)?;
                resume::check_resume(&op, rf, &identity)?;
                resume::restore_all(&op, &mut sys, &mut slots, &mut ctrls, &mut env, Restore::Resume)?;
                let (first, t0) = (op.clock.step, op.clock.t0.unwrap_or(0.0));
                env.out = op.output()?;
                crate::run::note_resume(&mut env.out, attrs, t0 + first as f64 * dt);
                crate::analysis::psi4::note_vectors_resumed(rf, &mut env.out, t0 + first as f64 * dt);
                env.log(&format!("{name}: resuming at step {first} (t = {})", t0 + first as f64 * dt));
                env.clock = Clock { t0, dt, first, steps: ((rf.evolution.t_end - t0) / dt).round() as usize };
                lineage = resume::resumed(&op, attrs, t0 + first as f64 * dt);
            } else {
                env.log_masses(&[mass]);
            }
        }
    }
    if rf.device.is_gpu() {
        opts.gpu()?;
        sys.make_gpu = opts.backend.clone().map(|b| (b, rf.clone()));
    }
    let spec = DriveSpec {
        checkpoint: Some(CkSpec { path: ck_path, minutes: opts.checkpoint_minutes, header: resume::run_file_header(SystemKind::PointStar, &identity, Some(crate::run::checkpoint::identity_v1::forms(rf)[0].clone()), lineage, attrs), keep_last: rf.evolution.keep_last_checkpoint }),
        stop_after: opts.stop_after_steps,
        output: Some(path),
        t_end: rf.evolution.t_end,
    };
    crate::run::drive::launch(&mut sys, &mut slots, &mut ctrls, &mut env, &spec)?;
    Ok(())
}
