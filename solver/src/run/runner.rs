//! Running a run file ([`crate::run::runfile`]) on the CPU, with output to one HDF5 file
//! ([`crate::run::output`]).
//!
//! The levels are nested boxes centred on `[grid] centre` (one level is a plain grid). Observers:
//!
//! | kind | keys (defaults) | columns |
//! |---|---|---|
//! | `constraints` | `level` (finest), `r_in` (0), `r_out` (0.8 × the level's half-width), `centre` (grid centre) | t, H_rms, M_rms |
//! | `adm` | `radius` (0.8 × the coarsest half-width, at most 4 cells from its face), `n_theta` (16) | t, M_ADM, J_z |
//! | `horizon` | `body` (from 1, or "common") or `centre`, `level` (finest), `r0`, `l_max` (6); with "common": the horizon round all punctures, searched once the punctures are within `max_separation` (3 total masses), and after a failed search only once their separation is below `retry_shrink` (0.9) times that of the failed search | t, M_irr, mean_radius, residual, J_x, J_y, J_z, M_H, chi, J_akv, lambda_akv, M_2, M_3, M_4, J_2, J_3, J_4 |
//! | `track` | — | t, then x_i, y_i, z_i per puncture |
//! | `psi4` | `radius` (0.8 × the coarsest half-width, at most 6 cells from its face), `n_theta` (48) | t, abs_psi4_20, abs_psi4_22, E_rad |
//! | `waves` | `radii` (as `psi4`), `l_max` (4), `n_theta` (48, or 2 l_max + 4 if that is more) | t, then per radius r and mode (l, m): `r<r>_l<l>m<m>_re`, `_im` (Ψ₄ modes, [`crate::analysis::waveforms`], each sphere on the finest level that holds it) |
//! | `neutrinos` (stars with `[neutrinos]`) | leakage: —; M1: `radii` ([0.8 × the coarsest half-width]), `n_theta` (16) | leakage: t, L_nue, L_anue, L_nux (erg/s, emitted by the matter), N_nue, N_anue, N_nux (1/s), E_nue, E_anue, E_nux (mean energies, MeV); M1: t, then per radius r the same nine as `r<r>_L_nue` … (through the sphere) |
//! | `fields` | `fields` (alpha, chi, K, H; + rho for stars; + nu_E, nu_flux_factor with M1), `levels` ("all"), `stride` (1), `precision` ("double"), `plane` (none: the volume; "xy", "xz" or "yz"), `plane_at` (the grid centre) | 3D data for ParaView/VisIt: `<name>_<series>.xmf` and one HDF5 file per output ([`crate::analysis::fields_output`]); in `<name>.h5` the series t, blocks and `<series>_blocks` |
//!
//! Every column of every observer is a dataset in the output file. Checkpoints make runs resumable
//! ([`RunOptions`]). On the GPU with `[device] kind = "gpu"` through a program that supplies
//! the steppers (roemer), computationally equivalent (identical to the last bit).

use crate::error::ResultExt;
#[cfg(test)]
use crate::run::output::RunOutput;
use crate::initial_data::punctures::{brill_lindquist, psi, BowenYork, BowenYorkData, InitialLapse, Puncture};
use crate::mesh::refinement_tree::{FollowTarget, PunctureTags, RefinedTree, RefinementTagger};
use crate::run::masses::Mass;
use crate::run::registry::Registry;
use crate::run::runfile::{InitialDataSpec, ObserveSpec, RunFile};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::path::Path;

#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod first_signal;
pub(crate) mod reach;
pub(crate) mod refined_fluid;

/// An observer's number key, `d` when not given (its type checked when the run file was read,
/// [`crate::run::runfile::check_observer`]).
pub(crate) fn key_f64(o: &ObserveSpec, k: &str, d: f64) -> f64 {
    o.number(k).unwrap_or(d)
}
/// An observer's whole-number key, `d` when not given (checked as [`key_f64`]).
pub(crate) fn key_usize(o: &ObserveSpec, k: &str, d: usize) -> usize {
    o.integer(k).unwrap_or(d)
}

pub use crate::run::{note_resume, RESUMED_BY};

/// Whether `rf` runs the fluid on refinement boxes: `kind = "stars"`, an extension's fluid, or a star with `[grid] levels > 1`,
/// a magnetised star (`[fluid.magnetic]`: the field lives on the cell-centred fluid's boxes, one
/// level included), or a star with a tabulated EOS (D Y_e is evolved by the cell-centred fluid only, so
/// a table runs there on one level too).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn refined_fluid_run(rf: &RunFile) -> bool {
    // (FUKA data with a table too: their Y_e is evolved by the cell-centred fluid)
    let fuka_table = rf.initial_data.imported().and_then(|l| l.fuka).and_then(|f| f.eos).is_some_and(|e| e.table.is_some());
    let tabulated = matches!(&rf.initial_data, InitialDataSpec::Tov { eos: Some(e), .. } if e.table.is_some()) || fuka_table;
    matches!(rf.initial_data, InitialDataSpec::Stars { .. } | InitialDataSpec::Fluid(_)) || (rf.initial_data.is_star() && rf.grid.levels > 1) || rf.evolution.mhd.is_some() || tabulated
}

/// The checks of a refined fluid run's stars that need no data ([`refined_fluid::check_stars`]): for `roemer
/// lorene-points`, before the boxes' points are written.
pub(crate) fn check_refined_stars(rf: &RunFile) -> Result<(), String> {
    refined_fluid::check_stars(rf)
}

/// The boxes of a refined fluid run (`refined_fluid_run`) with the stars' spacetime and fluid on every box.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn build_fluid_tree(rf: &RunFile) -> crate::Result<crate::hydro::fluid_tree::FluidTree> {
    build_fluid_tree_s(rf).or_kind(crate::Error::initial_data)
}

fn build_fluid_tree_s(rf: &RunFile) -> crate::Result<crate::hydro::fluid_tree::FluidTree> {
    refined_fluid::check_stars(rf)?;
    let mut ft = refined_fluid::build_fluid_tree(rf)?;
    // the physics of the built-in registry tables (`[neutrinos]`), as a run sets them up
    for (table, p) in builtin().physics_of(rf)? {
        p.setup_fluid(&mut ft, rf).map_err(|e| e.map_message(|m| format!("[{table}] {m}")))?;
    }
    Ok(ft)
}

/// The levels of `rf` with their initial data: one box per level centred on `[grid] centre`, or with
/// `[grid.chains]`, single boxes down to that level and one box per puncture below.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn build(rf: &RunFile) -> crate::Result<RefinedTree> {
    build_with(rf, None)
}

/// The registry the runner's functions without one use: the built-in pieces.
fn builtin() -> &'static Registry {
    Registry::builtin()
}

/// [`build`], with the tags of `tagger` (users, matter models) for an adaptive run: the boxes are
/// regridded on the initial data (up to four passes, until the layout settles) and the data are then set up
/// again on the final boxes.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn build_with(rf: &RunFile, tagger: Option<&dyn RefinementTagger>) -> crate::Result<RefinedTree> {
    build_in(rf, tagger, builtin()).or_kind(crate::Error::initial_data)
}

/// [`build_with`] with the pieces of `reg` (an extension's initial data and tables).
pub(crate) fn build_in(rf: &RunFile, tagger: Option<&dyn RefinementTagger>, reg: &Registry) -> crate::Result<RefinedTree> {
    build_with_masses(rf, tagger, reg).map(|b| b.0)
}

/// [`build_in`], the initial data that a build function made, and the masses of the holes and stars whose fields it set ([`crate::run::masses`]; a star with a fluid is
/// weighed on the grid by its own system, which has the fluid).
pub(crate) fn build_with_masses(rf: &RunFile, tagger: Option<&dyn RefinementTagger>, reg: &Registry) -> crate::Result<(RefinedTree, Vec<Mass>, Option<crate::run::registry::Prepared>)> {
    inputs_are_here(rf).map_err(crate::Error::initial_data)?;
    if refined_fluid_run(rf) {
        refined_fluid::check_stars(rf)?;
    }
    let ext = reg.prepared(rf)?;
    let mut r = layout_in(rf, reg)?;
    let mut masses = fill_initial(rf, &mut r, ext.as_ref())?;
    if let Some(a) = &rf.grid.adaptive {
        let mut changed = false;
        for _ in 0..4 {
            let report = regrid_run(a, &mut r, &initial_punctures(rf), tagger)?;
            changed |= report.changed;
            if !report.changed {
                break;
            }
        }
        if changed {
            masses = fill_initial(rf, &mut r, ext.as_ref())?;
        }
    }
    // (an extension's data fill the boxes and say nothing of masses: asked here, once the boxes are final)
    if let Some(d) = &ext {
        masses = crate::run::masses::registered(d.data.as_ref())?;
    }
    Ok((r, masses, ext))
}

/// What the boxes follow and chains are built around: the punctures, else the stars, else an extension's
/// objects ([`crate::run::registry::InitialData::positions`]).
pub(crate) fn follow_positions_in(rf: &RunFile, reg: &Registry) -> Result<Vec<[f64; 3]>, String> {
    // (an extension's stars were asked for their places when the file was read)
    if let InitialDataSpec::Fluid(f) = &rf.initial_data {
        return Ok(f.positions.clone());
    }
    Ok(match reg.initial_data_of(rf)? {
        Some(d) => d.positions(),
        None => rf.initial_data.follow_positions(),
    })
}

/// The punctures' initial positions (`kind = "punctures"` or `"xcts"` black holes; none for other data).
fn initial_punctures(rf: &RunFile) -> Vec<[f64; 3]> {
    rf.initial_data.puncture_positions()
}

/// One regrid of an adaptive run: the criterion, the punctures' tags (`puncture_points`) at `punctures`, and
/// `tagger`'s.
pub(crate) fn regrid_run(a: &crate::run::runfile::AdaptiveSpec, r: &mut RefinedTree, punctures: &[[f64; 3]], tagger: Option<&dyn RefinementTagger>) -> crate::Result<crate::mesh::refinement_tree::RegridReport> {
    let pt = PunctureTags { positions: punctures.to_vec(), points: a.puncture_points };
    let mut all: Vec<&dyn RefinementTagger> = Vec::new();
    if a.puncture_points > 0 {
        all.push(&pt);
    }
    if let Some(t) = tagger {
        all.push(t);
    }
    let any = crate::mesh::refinement_tree::adaptive::AnyTagger(all);
    r.regrid(&a.settings, (!any.0.is_empty()).then_some(&any as &dyn RefinementTagger))
}

/// The boxes of `rf` (fields not set).
pub(crate) fn layout(rf: &RunFile) -> Result<RefinedTree, String> {
    layout_in(rf, builtin())
}

/// [`layout`] with the pieces of `reg`: an extension's objects for chains, and the matter of its initial data or
/// tables on every box ([`Registry::matter_of`]).
pub(crate) fn layout_in(rf: &RunFile, reg: &Registry) -> Result<RefinedTree, String> {
    let g = &rf.grid;
    let layout: Vec<Vec<(Z4cGrid, [f64; 3])>> = match g.chains_from {
        Some(c) => {
            // one chain per puncture, or per star
            let ps = follow_positions_in(rf, reg)?;
            if ps.is_empty() {
                return Err("[grid.chains] needs punctures or stars".into());
            }
            let mut l = RefinedTree::puncture_layout(g.points, g.chain_points, g.spacing, g.levels, c, g.centre, &ps);
            // the common region: the last single box, of its own size
            if g.common_points != g.points {
                let h = g.spacing / (1u64 << (c - 1)) as f64;
                l[c - 1][0].0 = Z4cGrid::new(g.common_points, h, Z4cBoundary::Sommerfeld);
            }
            l
        }
        None => (0..g.levels)
            .map(|l| {
                let h = g.spacing / (1u64 << l) as f64;
                vec![(Z4cGrid::new(g.points, h, if g.periodic { Z4cBoundary::Periodic } else { Z4cBoundary::Sommerfeld }), g.centre)]
            })
            .collect(),
    };
    // (beside a fluid the boxes carry no other matter)
    let matter = if matches!(rf.initial_data, InitialDataSpec::Fluid(_)) { None } else { reg.matter_of(rf)? };
    let layout = match matter {
        Some(m) => RefinedTree::layout_with_matter(layout, m),
        None => layout,
    };
    let mut r = RefinedTree::new(layout)?;
    if rf.evolution.join_order != r.join_order() {
        r.set_join_order(rf.evolution.join_order)?;
    }
    if rf.evolution.join_edges != r.edges() {
        r.set_edges(rf.evolution.join_edges)?;
    }
    // (a periodic box is one level; the cosmological system lays out its own grid)
    match g.periodic {
        true => r.levels[0][0].grid.set_centred(),
        false => r.levels[0][0].grid.set_radpower(rf.evolution.radpower()),
    }
    Ok(r)
}

/// The regular part u of ψ at every puncture, from the finest box that holds it, and its value on the level above.
struct AtPunctures {
    finest: Vec<(usize, usize)>,
    u: Vec<f64>,
    coarser: Vec<Option<f64>>,
}

impl AtPunctures {
    fn new(r: &RefinedTree, positions: &[[f64; 3]]) -> Self {
        Self { finest: positions.iter().map(|p| r.finest_at(*p)).collect(), u: vec![f64::NAN; positions.len()], coarser: vec![None; positions.len()] }
    }
    /// Box `b` of level `l` is solved: `u` in it and `parent` in the box it lies in, by puncture.
    fn solved(&mut self, l: usize, b: usize, u: impl Fn(usize) -> Option<f64>, parent: impl Fn(usize) -> Option<f64>) {
        for i in 0..self.finest.len() {
            if self.finest[i] == (l, b) {
                self.u[i] = u(i).unwrap_or(f64::NAN);
                self.coarser[i] = parent(i);
            }
        }
    }
    fn masses(&self, holes: &[BowenYork], solver: &str) -> Vec<Mass> {
        let mut m = crate::run::masses::punctures(holes, &self.u, solver, None);
        for (i, m) in m.iter_mut().enumerate() {
            m.error = self.coarser[i].map(|c| format!("{:.1e} (change from the next coarser level, which gives this level's boundary values)", (holes[i].mass * (self.u[i] - c)).abs()));
        }
        m
    }
}

/// Set the initial data of `rf` on every box of `r` (`ext`: those that a build function made from `rf`). Returns the masses of
/// the holes among them.
fn fill_initial(rf: &RunFile, r: &mut RefinedTree, ext: Option<&crate::run::registry::Prepared>) -> crate::Result<Vec<Mass>> {
    let mut masses = Vec::new();
    let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
    match &rf.initial_data {
        InitialDataSpec::Flat => r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3])),
        InitialDataSpec::Punctures(ps, solver) => {
            punctures_off_grid(r, &rf.initial_data.puncture_positions(), None)?;
            let all: Vec<BowenYork> = ps.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect();
            let bowen_york = ps.iter().any(|p| p.momentum != [0.0; 3] || p.spin != [0.0; 3]);
            if !bowen_york {
                let bl: Vec<Puncture> = ps.iter().map(|p| Puncture { mass: p.mass, position: p.position }).collect();
                r.fill_from_adm(brill_lindquist(bl, lapse));
                masses = crate::run::masses::punctures(&all, &vec![0.0; all.len()], "Brill–Lindquist data, exact", Some("rounding only".into()));
            } else if let crate::run::runfile::PunctureSolver::Spectral(res) = solver {
                // solved once on all of space, then evaluated on every box (global coordinates)
                let data = crate::initial_data::two_punctures::TwoPunctures::solve(&all, *res)?;
                r.fill_from_adm(data.adm(lapse));
                let (m, spread) = data.adm_mass_and_spread();
                let how = format!("puncture equation, spectral solver ({} Newton steps, residual {:.1e})", data.newton_iterations, data.residual);
                let error = format!("{spread:.1e} (spread of the ADM mass {m:.6} over directions at infinity)");
                masses = crate::run::masses::punctures(&all, &data.u_at_punctures(), &how, Some(error));
            } else {
                // the puncture equation, level by level: the coarsest box with the far-field boundary values, every
                // finer box with u on its boundary layers interpolated from its parent's solution (so the data do
                // not depend on the boxes' sizes), each in its own (local) coordinates
                let mut at = AtPunctures::new(r, &rf.initial_data.puncture_positions());
                let mut solved: Vec<Vec<BowenYorkData>> = Vec::new();
                let mut solved_origins: Vec<Vec<[f64; 3]>> = Vec::new();
                for l in 0..r.levels.len() {
                    let mut this_level = Vec::new();
                    for (b, node) in r.levels[l].iter_mut().enumerate() {
                        let o = node.origin;
                        let local: Vec<BowenYork> = ps
                            .iter()
                            .map(|p| BowenYork { mass: p.mass, position: [p.position[0] - o[0], p.position[1] - o[1], p.position[2] - o[2]], momentum: p.momentum, spin: p.spin })
                            .collect();
                        let (n, h) = (node.grid.n(), node.grid.h());
                        let data = if l == 0 {
                            BowenYorkData::solve(local, n, h, 1e-10)?
                        } else {
                            let parent = &solved[l - 1][node.parent];
                            let po = solved_origins[l - 1][node.parent];
                            let from_parent = move |x: [f64; 3]| {
                                parent.u_at([x[0] + o[0] - po[0], x[1] + o[1] - po[1], x[2] + o[2] - po[2]]).unwrap_or(f64::NAN)
                            };
                            BowenYorkData::solve_with_boundary(local, n, h, 1e-10, Some(&from_parent))?
                        };
                        if data.u.iter().any(|v| !v.is_finite()) {
                            return Err(format!("Bowen–York data on level {}: a box's boundary lies outside its parent", l + 1).into());
                        }
                        node.grid.fill_from_adm(data.adm(lapse));
                        let local = |i: usize, o: [f64; 3]| std::array::from_fn(|a| all[i].position[a] - o[a]);
                        at.solved(l, b, |i| data.u_at(local(i, o)), |i| (l > 0).then(|| solved[l - 1][node.parent].u_at(local(i, solved_origins[l - 1][node.parent]))).flatten());
                        this_level.push(data);
                    }
                    solved_origins.push(r.levels[l].iter().map(|nd| nd.origin).collect());
                    solved.push(this_level);
                }
                masses = at.masses(&all, "puncture equation, finite differences level by level");
            }
        }
        InitialDataSpec::Xcts(spec) => {
            if spec.star.is_some() {
                // a star's spacetime: solved by the fluid branch of run_with, on its one level
                let tov = xcts_star_tov(spec);
                let sol = solve_xcts_star(spec, &tov, rf.grid.points, rf.grid.spacing)?;
                r.levels[0][0].grid.fill_from_adm(sol.adm(xcts_gauge(spec, lapse)));
            } else {
                punctures_off_grid(r, &rf.initial_data.puncture_positions(), None)?;
                masses = build_xcts_black_holes(r, spec, lapse)?;
            }
        }
        // the star's spacetime on its one level (the fluid itself is set up by the fluid branch of run_with)
        InitialDataSpec::Tov { k, gamma, rho_c, eos, .. } if r.levels.len() == 1 => {
            let tov = crate::hydro::fluid3d::Tov::solve_eos(&crate::run::runfile::star_eos(*gamma, eos), *k, *rho_c);
            r.levels[0][0].grid.fill_from_adm(|x| tov.at(x).0);
        }
        // stars on refined levels: every box (global coordinates)
        InitialDataSpec::Tov { k, gamma, rho_c, eos, .. } => {
            let tov = crate::hydro::fluid3d::Tov::solve_eos(&crate::run::runfile::star_eos(*gamma, eos), *k, *rho_c);
            r.fill_from_adm(|x| tov.at(x).0);
        }
        InitialDataSpec::Stars { gamma, stars, eos, .. } => {
            let eos = crate::run::runfile::star_eos(*gamma, eos);
            let ms: Vec<crate::hydro::fluid_tree::stars::MovingStar> =
                stars.iter().map(|s| crate::hydro::fluid_tree::stars::MovingStar { tov: crate::hydro::fluid3d::Tov::solve_eos(&eos, s.k, s.rho_c), position: s.position, velocity: s.velocity }).collect();
            r.fill_from_adm(|x| crate::hydro::fluid_tree::stars::superposed(&ms, x).0);
        }
        // imported data (roadmap 5g): the values at every point of every box (the fluid is set up by run_fluid)
        InitialDataSpec::Lorene(spec) => {
            let data = crate::initial_data::lorene::LoreneData::read(std::path::Path::new(&spec.file))?;
            for node in r.levels.iter_mut().flatten() {
                fill_lorene(&mut node.grid, node.origin, &data, spec, lapse)?;
            }
        }
        // FUKA's data (0.10): as LORENE's
        InitialDataSpec::Other { kind, .. } if kind == crate::initial_data::fuka::KIND => {
            let spec = rf.initial_data.imported().ok_or("[initial_data] kind = \"fuka\": its keys")?;
            let data = crate::initial_data::lorene::LoreneData::read(std::path::Path::new(&spec.file))?;
            for node in r.levels.iter_mut().flatten() {
                fill_lorene(&mut node.grid, node.origin, &data, &spec, lapse)?;
            }
        }
        InitialDataSpec::Other { kind, .. } | InitialDataSpec::Fluid(crate::run::runfile::FluidDataSpec { kind, .. }) => match ext {
            Some(d) => d.fill(r, rf).map_err(|e| e.prefixed(format!("[initial_data] {kind}")))?,
            None => return Err(format!("initial data kind '{kind}' is provided by an extension, which this program does not have").into()),
        },
    }
    let _ = psi;
    Ok(masses)
}

/// The spacetime of imported LORENE data on a box centred at `origin`, after checking that every point was
/// evaluated: the data set's lapse and shift, or the standard initial gauge (`lapse`, zero shift).
pub(crate) fn fill_lorene(grid: &mut Z4cGrid, origin: [f64; 3], data: &crate::initial_data::lorene::LoreneData, spec: &crate::run::runfile::LoreneSpec, lapse: InitialLapse) -> Result<(), String> {
    let n = grid.n();
    let global = |x: [f64; 3]| [x[0] + origin[0], x[1] + origin[1], x[2] + origin[2]];
    data.check_covers((0..n * n * n).map(|p| global(grid.point(p / (n * n), (p / n) % n, p % n))))?;
    let adm = data.adm((!spec.gauge_from_data).then_some(lapse));
    grid.fill_from_adm(|x| adm(global(x)));
    Ok(())
}

/// With the initial lapse α = 1 ([`InitialLapse::One`]) a puncture closer than this many cells (of the finest box
/// holding it) to a grid point is refused: the huge values of ψ at that point blow the gauge up within the first
/// steps. Measured (16 Dec 2026) with a puncture of mass 1 on three levels of 33 points, finest h = 0.125,
/// moved from the point at the origin along (3, 2, 1): at 0.30 cells (an offset of (0.03, 0.02, 0.01)) and 0.45 cells
/// the shift blew up by t = 0.375; at 0.5, 0.55, 0.6, 0.75 and 0.87 cells (half a cell along each axis) the run went
/// to t = 10. So the limit is the smallest distance that ran. The pre-collapsed lapse α = ψ⁻² has no such limit.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const NEAR_POINT_CELLS: f64 = 0.5;

/// No puncture on a grid point of any box (the data would not be finite there); with `lapse` =
/// Some([`InitialLapse::One`]) none closer than [`NEAR_POINT_CELLS`] cells to a point of the finest box holding it
/// (the data are finite, but the evolution blows up: checked by `roemer check` and before a run, not when the data
/// alone are built).
fn punctures_off_grid(r: &RefinedTree, positions: &[[f64; 3]], lapse: Option<InitialLapse>) -> Result<(), String> {
    for (i, p) in positions.iter().enumerate() {
        for (l, level) in r.levels.iter().enumerate() {
            for node in level {
                let (h, o, n) = (node.grid.h(), node.origin, node.grid.n());
                let on_point = (0..3).all(|a| {
                    let s = (p[a] - o[a]) / h + 0.5 * (n - 1) as f64;
                    (s - s.round()).abs() < 1e-6
                });
                if on_point {
                    return Err(format!("puncture {} at {:?} lies on a grid point of level {}: move it by half a cell", i + 1, p, l + 1));
                }
            }
        }
        if lapse == Some(InitialLapse::One) {
            let (l, b) = r.finest_at(*p);
            let node = &r.levels[l][b];
            let (h, o, n) = (node.grid.h(), node.origin, node.grid.n());
            let d = (0..3)
                .map(|a| {
                    let s = (p[a] - o[a]) / h + 0.5 * (n - 1) as f64;
                    (s - s.round()).powi(2)
                })
                .sum::<f64>()
                .sqrt();
            if d < NEAR_POINT_CELLS {
                return Err(format!(
                    "puncture {} at {:?} lies {d:.2} cells from a grid point of level {} (h = {h}): with the initial lapse 1 a puncture this close to a point blows the gauge up; move it at least {NEAR_POINT_CELLS} cells away (half a cell along each axis is safest), or use [gauge] initial = \"pre_collapsed\"",
                    i + 1,
                    p,
                    l + 1
                ));
            }
        }
    }
    Ok(())
}

/// The initial lapse and shift of `kind = "xcts"`: the solve's (None), or the standard ones.
pub(crate) fn xcts_gauge(spec: &crate::run::runfile::XctsSpec, lapse: InitialLapse) -> Option<InitialLapse> {
    (!spec.solved_gauge).then_some(lapse)
}

fn xcts_options(spec: &crate::run::runfile::XctsSpec) -> crate::initial_data::xcts::XctsOptions {
    crate::initial_data::xcts::XctsOptions { tolerance: spec.tolerance, ..Default::default() }
}

/// The TOV solution of `kind = "xcts"` with a star.
fn xcts_star_tov(spec: &crate::run::runfile::XctsSpec) -> crate::hydro::fluid3d::Tov {
    let st = spec.star.as_ref().expect("a star");
    crate::hydro::fluid3d::Tov::solve_eos(&crate::run::runfile::star_eos(st.gamma, &st.eos), st.k, st.rho_c)
}

/// The XCTS solve for a star (its TOV profile as the matter source) on one grid with far-field boundary values.
pub(crate) fn solve_xcts_star(spec: &crate::run::runfile::XctsSpec, tov: &crate::hydro::fluid3d::Tov, n: usize, h: f64) -> Result<crate::initial_data::xcts::XctsSolution, String> {
    let matter = crate::initial_data::xcts::TovMatter(tov);
    let problem = crate::initial_data::xcts::XctsProblem { matter: Some(&matter), omega: spec.omega, ..Default::default() };
    let sol = crate::initial_data::xcts::solve(&problem, &crate::initial_data::xcts::XctsGrid::new(n, h, [0.0; 3]), &xcts_options(spec))?;
    is_the_star(&sol, tov)?;
    Ok(sol)
}

/// The largest relative difference between ψ of an XCTS star and of the star asked for. With four points to the radius the right solution is within
/// 0.05 % (K = 100, Γ = 2, ρ_c = 1.28e-3) to 1.7 % (7.993e-3), with nine within 0.1 %. The other solution of the same density was 4 % (3.4e-3,
/// 16 % less rest mass) and 22 % away (7.993e-3).
const XCTS_STAR_TOLERANCE: f64 = 0.02;

/// An error if the solution is not the star that was asked for: ψ against the TOV solution's at every point.
fn is_the_star(sol: &crate::initial_data::xcts::XctsSolution, tov: &crate::hydro::fluid3d::Tov) -> Result<(), String> {
    let mut worst = (0.0f64, 0.0, 0.0);
    let c = |i: usize| crate::spacetime::boundary::coord(i, sol.n, sol.h);
    for p in 0..sol.n.pow(3) {
        let x = [c(p / (sol.n * sol.n)), c(p / sol.n % sol.n), c(p % sol.n)];
        let (got, want) = (sol.at_index(p).psi, tov.at(x).0 .0[0].powf(0.25));
        let e = (got / want - 1.0).abs();
        // (a value that is not a number counts as wrong)
        if e.is_nan() || e > worst.0 {
            worst = (if e.is_nan() { f64::INFINITY } else { e }, got, want);
        }
    }
    if worst.0 <= XCTS_STAR_TOLERANCE {
        return Ok(());
    }
    Err(format!(
        "[initial_data] kind = \"xcts\": the solution is not the star asked for: its conformal factor is {:.4} where the star's is {:.4} ({:.1} % apart, {:.0} % allowed). Use a finer [grid] spacing, or kind = \"tov\" for a star alone",
        worst.1,
        worst.2,
        100.0 * worst.0,
        100.0 * XCTS_STAR_TOLERANCE
    ))
}

/// XCTS black holes, level by level: the coarsest box with far-field boundary values, every finer box with
/// the regular parts on its boundary layers (and as its first guess) interpolated from its parent's solution,
/// as the Bowen–York solve does.
fn build_xcts_black_holes(r: &mut RefinedTree, spec: &crate::run::runfile::XctsSpec, lapse: InitialLapse) -> Result<Vec<Mass>, String> {
    use crate::initial_data::xcts::{solve, XctsGrid, XctsProblem, XctsSolution};
    let problem = XctsProblem {
        black_holes: spec.black_holes.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect(),
        lapse_at_puncture: spec.lapse_at_puncture,
        omega: spec.omega,
        ..Default::default()
    };
    let opts = xcts_options(spec);
    let mut at = AtPunctures::new(r, &spec.black_holes.iter().map(|p| p.position).collect::<Vec<_>>());
    let mut worst = 0.0f64;
    let mut parents: Vec<XctsSolution> = Vec::new();
    for l in 0..r.levels.len() {
        let mut this_level = Vec::new();
        for (b, node) in r.levels[l].iter_mut().enumerate() {
            let (n, h, o) = (node.grid.n(), node.grid.h(), node.origin);
            let sol = if l == 0 {
                solve(&problem, &XctsGrid::new(n, h, o), &opts)?
            } else {
                let parent = &parents[node.parent];
                let from_parent = |x: [f64; 3]| parent.regular_at(x);
                let grid = XctsGrid { n, h, origin: o, boundary: Some(&from_parent), fixed: None, initial: Some(&from_parent) };
                solve(&problem, &grid, &opts).map_err(|e| format!("level {}: {e}", l + 1))?
            };
            node.grid.fill_from_adm(sol.adm(xcts_gauge(spec, lapse)));
            let u = |s: &XctsSolution, i: usize| s.regular_at(problem.black_holes[i].position).map(|v| v[0]);
            at.solved(l, b, |i| u(&sol, i), |i| (l > 0).then(|| u(&parents[node.parent], i)).flatten());
            worst = worst.max(sol.residual);
            this_level.push(sol);
        }
        parents = this_level;
    }
    Ok(at.masses(&problem.black_holes, &format!("XCTS equations, finite differences level by level (largest residual {worst:.1e})")))
}

/// Checks that need the levels' geometry: every horizon search must start inside its level, with
/// the four cells of margin the finder's stencils need (the start is 1.3 × r0 about its centre).
pub fn validate(rf: &RunFile) -> crate::Result<()> {
    validate_in(rf, builtin()).or_kind(crate::Error::run_file)
}

/// [`validate`] with the pieces of `reg` (an extension's observers, initial data and tables).
pub(crate) fn validate_in(rf: &RunFile, reg: &Registry) -> crate::Result<()> {
    let g = &rf.grid;
    if let Some(e) = crate::run::cards::refusal(rf) {
        return Err(e.into());
    }
    if rf.device.memory.ram_expansion && rf.initial_data.is_star() && !refined_fluid_run(rf) {
        return Err("[device] ram_expansion does not take stars on one level: give the star refined levels ([grid] levels > 1), or leave the key out".into());
    }
    reg.check_pieces(rf)?;
    reg.physics_of(rf)?;
    let punctures = rf.initial_data.puncture_positions();
    let half0 = (g.points - 1) as f64 / 2.0 * g.spacing;
    // every black hole must fit: its horizon (radius m/2 in these coordinates for a single puncture of bare mass m)
    // inside the domain, and not larger than the finest box around it (else no level resolves it)
    let masses: Vec<f64> = match &rf.initial_data {
        InitialDataSpec::Punctures(ps, _) => ps.iter().map(|p| p.mass).collect(),
        InitialDataSpec::Xcts(x) => x.black_holes.iter().map(|p| p.mass).collect(),
        _ => Vec::new(),
    };
    for (i, (p, m)) in punctures.iter().zip(&masses).enumerate() {
        let r_h = 0.5 * m;
        let off = |c: [f64; 3]| (0..3).map(|a| (p[a] - c[a]).abs()).fold(0.0f64, f64::max);
        if m.is_nan() || *m <= 0.0 {
            return Err(format!("puncture {}: mass {m} must be positive", i + 1).into());
        }
        if off(g.centre) + r_h >= half0 {
            return Err(format!(
                "puncture {} (mass {m} at {p:?}): its horizon (radius about m/2 = {r_h:.3}) does not fit in the domain (half-width {half0:.3} about {:?}); make the domain larger or the mass smaller",
                i + 1,
                g.centre
            ).into());
        }
        // the finest level whose box holds the puncture (levels of chains: one box on each puncture); adaptive
        // levels are laid out at run time and not checked here
        let fixed = g.adaptive.as_ref().map_or(g.levels, |a| a.settings.from.max(1).min(g.levels));
        if let Some((l, half)) = crate::run::coarse_holes::finest_box(g, *p, fixed)
            && r_h > half
        {
            return Err(format!(
                "puncture {} (mass {m} at {p:?}): its horizon (radius about m/2 = {r_h:.3}) is larger than the finest box around it (level {}, half-width {half:.3}); use fewer levels or more points per box",
                i + 1,
                l + 1
            ).into());
        }
    }
    reach::check(rf)?;
    let star = rf.initial_data.is_star();
    for (i, o) in rf.observe.iter().enumerate() {
        // (a cosmological run's fields are its own: cosmology::run checks them)
        if o.kind == "fields" && !crate::spacetime::cosmology::run::is_cosmological(rf) {
            let spec = crate::analysis::fields_output::FieldsSpec::parse(o, g.levels, star).map_err(|e| format!("[[observe {}]] {e}", i + 1))?;
            if rf.evolution.mhd.is_none()
                && let Some(f) = spec.fields.iter().find(|f| crate::analysis::fields_output::MAGNETIC_FIELDS.contains(&f.as_str()))
            {
                return Err(format!("[[observe {}]] fields observer: '{f}' needs the magnetic field ([fluid.magnetic])", i + 1).into());
            }
            // a plane that misses every chosen level would give outputs without a point (levels whose boxes move or are
            // adaptive are not looked at: only level 1 is known to stay)
            if let Some((a, Some(at))) = spec.plane {
                let fixed = |l: usize| l == 0 || (g.adaptive.is_none() && g.follow.is_none() && g.chains_from.is_none_or(|c| l < c));
                let holds = |l: usize| (at - g.centre[a]).abs() <= (g.points_of_level(l) as f64 / 2.0) * g.spacing / (1u64 << l) as f64;
                if !holds(0) || spec.levels.iter().all(|&l| fixed(l) && !holds(l)) {
                    return Err(format!("[[observe {}]] fields observer: plane_at = {at} lies outside the levels to write: no point would be written", i + 1).into());
                }
            }
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind == "tracers" {
            if !star {
                return Err(format!("[[observe {}]] tracers ride on a fluid (initial_data kind = \"tov\", \"stars\" or \"xcts\" with a star)", i + 1).into());
            }
            crate::hydro::tracers::TracerSpec::parse(o).map_err(|e| format!("[[observe {}]] {e}", i + 1))?;
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind != "horizon" {
            continue;
        }
        let l = key_usize(o, "level", g.levels).clamp(1, g.levels) - 1;
        let h = g.spacing / (1u64 << l) as f64;
        // the boxes of adaptive levels are only known at run time (a search that does not fit gives NaN rows)
        if g.adaptive.as_ref().is_some_and(|a| l >= a.settings.from) {
            continue;
        }
        let chain = g.chains_from.is_some_and(|c| l >= c);
        let half = (if chain { g.chain_points } else { g.points_of_level(l) } - 1) as f64 / 2.0 * h;
        let centre = match o.body() {
            Some(k) if k >= 1 && k <= punctures.len() => punctures[k - 1],
            Some(k) => return Err(format!("[[observe {}]] body = {k}: there are {} punctures", i + 1, punctures.len()).into()),
            // a common horizon on a level of chains is searched once the chains have merged
            None if chain => continue,
            None => g.centre,
        };
        // a chain's box is centred on its puncture to within half a parent cell
        let off = if chain { h } else { (0..3).map(|a| (centre[a] - g.centre[a]).abs()).fold(0.0, f64::max) };
        let reach = 1.3 * o.number_or_default("r0") + off;
        if reach > half - 4.0 * h {
            return Err(format!(
                "[[observe {}]] horizon: the search starts at radius {:.3} about its centre, which needs a level of half-width ≥ {:.3}; level {} has {half:.3}: lower r0 or choose a coarser level",
                i + 1,
                1.3 * o.number_or_default("r0"),
                reach + 4.0 * h,
                l + 1
            ).into());
        }
    }
    Ok(())
}

/// The points of all boxes of `rf` as laid out at the start.
fn total_points(rf: &RunFile, reg: &Registry) -> usize {
    let g = &rf.grid;
    let n_punct = follow_positions_in(rf, reg).map_or(0, |p| p.len());
    match g.chains_from {
        Some(c) => g.points.pow(3) * (c - 1) + g.common_points.pow(3) + g.chain_points.pow(3) * n_punct * (g.levels - c),
        None => g.points.pow(3) * g.levels,
    }
}

/// The processor memory a run of `rf` needs, in GB, as [`describe`] reports it: the spacetime (about nine copies
/// of its 22 fields per point) and, for stars on refined levels, the fluid on every cell. (Runs on the GPU keep the
/// state on the processor too.)
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn memory_estimate_gb(rf: &RunFile) -> f64 {
    memory_estimate_gb_in(rf, builtin())
}

/// The fields per point of the spacetime of `rf`: the 22 of Z4c and the boxes' matter's.
fn fields_per_point(rf: &RunFile, reg: &Registry) -> f64 {
    22.0 + reg.matter_of(rf).ok().flatten().map_or(0, |m| m.field_names().len()) as f64
}

/// [`memory_estimate_gb`] with the pieces of `reg` (the matter of an extension's initial data or tables).
pub(crate) fn memory_estimate_gb_in(rf: &RunFile, reg: &Registry) -> f64 {
    let pts = total_points(rf, reg) as f64;
    let fluid = if refined_fluid_run(rf) { pts * refined_fluid::FLUID_DOUBLES_PER_CELL * 8.0 / 1e9 } else { 0.0 };
    // the physics of registry tables (`[neutrinos]`: optical depths, radiation)
    let physics: f64 = reg.physics_of(rf).map_or(0.0, |ps| ps.iter().map(|(_, p)| p.memory_doubles_per_point()).sum());
    pts * fields_per_point(rf, reg) * 8.0 * 9.0 / 1e9 + fluid + pts * physics * 8.0 / 1e9
}

/// The boxes of `rf` as laid out at the start (per level: points per side and parent index), from the grid section:
/// single boxes up to the common region, then one chain box per star or puncture; with `merged` the chains' boxes of
/// each level merged into one, as when the stars meet: the largest cube the tree makes of two boxes
/// ([`crate::mesh::refinement_tree::merged_points_at_most`]).
fn grid_layout(rf: &RunFile, n_obj: usize, merged: bool) -> crate::run::residency::Layout {
    let g = &rf.grid;
    (0..g.levels)
        .map(|l| match g.chains_from {
            Some(c) if l >= c && merged => vec![(crate::mesh::refinement_tree::merged_points_at_most(g.chain_points), 0)],
            Some(c) if l >= c => (0..n_obj).map(|k| (g.chain_points, if l == c { 0 } else { k })).collect(),
            _ => vec![(g.points_of_level(l), 0)],
        })
        .collect()
}

/// What a refined fluid run of `rf` evolves, for its memory on the GPU.
fn fluid_physics(rf: &RunFile) -> crate::run::residency::FluidPhysics {
    let scheme = rf.sections.get("neutrinos").and_then(|t| t.get("scheme")).and_then(|v| v.as_str());
    crate::run::residency::FluidPhysics {
        cowling: rf.evolution.cowling,
        reflux: true,
        mhd: rf.evolution.mhd.is_some(),
        table: table_spec(rf).is_some(),
        leakage: scheme == Some("leakage"),
        m1: scheme == Some("m1"),
        fourth: rf.evolution.coupling == crate::hydro::fluid_cells::Coupling::FourthOrder,
    }
}

/// The tabulated equation of state of `rf`'s stars, if any (`[fluid.eos] kind = "tabulated"`, also with FUKA data).
pub(crate) fn table_spec(rf: &RunFile) -> Option<crate::run::runfile::EosSpec> {
    match &rf.initial_data {
        InitialDataSpec::Tov { eos: Some(e), .. } | InitialDataSpec::Stars { eos: Some(e), .. } if e.table.is_some() => Some(e.clone()),
        d => d.imported().and_then(|x| x.fuka).and_then(|f| f.eos).filter(|e| e.table.is_some()),
    }
}

/// The buffers of a refined fluid run of `rf` on the GPU.
struct FluidBuffers {
    /// Of the boxes and shared, at the start and, with a chain of boxes per star, once those have merged into the largest box the tree makes of two.
    bytes: Vec<(Vec<Vec<crate::run::residency::BoxBytes>>, u64)>,
    /// The equation of state's table.
    table: u64,
    /// While the boxes merge, without RAM expansion.
    peak: Option<u64>,
}

fn fluid_buffers(rf: &RunFile, n_punct: usize) -> FluidBuffers {
    use crate::run::residency::{bytes_without_expansion, fluid_bytes, largest_shared_buffer, lent};
    let (g, ph) = (&rf.grid, fluid_physics(rf));
    let table = table_spec(rf).and_then(|e| e.build().ok()).map_or(0, |e| match e {
        crate::hydro::eos::Eos::Tabulated(t) => 8 * t.table.data.len() as u64,
        _ => 0,
    });
    let chains = g.chains_from.filter(|&c| c < g.levels && n_punct > 1);
    let layouts = match chains {
        Some(_) => vec![grid_layout(rf, n_punct, false), grid_layout(rf, n_punct, true)],
        None => vec![grid_layout(rf, n_punct.max(1), false)],
    };
    let bytes: Vec<_> = layouts.iter().map(|l| fluid_bytes(l, &ph)).collect();
    let peak = chains.map(|c| {
        let merged = bytes_without_expansion(&bytes[1].0, bytes[1].1);
        let old: u64 = bytes[0].0[c..].iter().flatten().map(|b| b.without_expansion).sum();
        let largest_old = layouts[0].iter().flatten().map(|b| b.0).max().unwrap_or(2);
        let work = |k: usize| bytes[k].1 + lent(&bytes[k].0);
        (merged - work(1) + old + work(0)).max(merged + largest_shared_buffer(largest_old, &ph))
    });
    FluidBuffers { bytes, table, peak }
}

/// The least that a refined fluid run of `rf` needs of the card's free memory: at the start, and at the merger if its stars have boxes of
/// their own. With RAM expansion: with every box in the computer's main memory.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn fluid_card_bytes(rf: &RunFile, reg: &Registry) -> Vec<(&'static str, u64)> {
    use crate::run::residency::{bytes_without_expansion, least_budget};
    let FluidBuffers { bytes, table, peak } = fluid_buffers(rf, follow_positions_in(rf, reg).map_or(0, |p| p.len()));
    let ram = rf.device.memory.ram_expansion;
    let needs = bytes.iter().map(|(boxes, shared)| if ram { least_budget(boxes, *shared) } else { bytes_without_expansion(boxes, *shared) });
    let mut all: Vec<_> = ["at the start", "when the stars' boxes merge"].into_iter().zip(needs.map(|b| b + table)).collect();
    if let (false, Some(peak), Some(last)) = (ram, peak, all.get_mut(1)) {
        last.1 = peak + table;
    }
    all
}

/// `roemer check`'s line on the card's memory of a refined fluid run on the GPU ([`crate::run::residency`]): every buffer
/// the GPU allocates, at the start and after the chains' boxes merge (the stars meeting: one box per
/// chain level, and the shared work arrays sized for it), the table, the driver's context; the failure ring once a
/// horizon exists; with `[device] ram_expansion = true` the plan for both layouts.
fn gpu_memory_line(rf: &RunFile, _reg: &Registry, n_punct: usize) -> String {
    use crate::run::residency::{bytes_without_expansion, plan, CONTEXT_BYTES};
    let g = &rf.grid;
    let gb = |b: u64| b as f64 / 1e9;
    let FluidBuffers { bytes, table, peak } = fluid_buffers(rf, n_punct);
    let without_expansion: Vec<u64> = bytes.iter().map(|(b, sh)| bytes_without_expansion(b, *sh)).collect();
    let extra = table + CONTEXT_BYTES;
    let mut s = format!(
        "; on the GPU about {:.2} GB of its memory at the start ({:.2} GB of buffers{}, {:.2} GB the driver's context)",
        gb(without_expansion[0] + extra),
        gb(without_expansion[0]),
        if table > 0 { format!(", {:.2} GB the table", gb(table)) } else { String::new() },
        gb(CONTEXT_BYTES)
    );
    if let Some(&m) = without_expansion.get(1) {
        // without RAM expansion the merged boxes are made while the old ones still exist (with the old work arrays), then each work
        // array grows for the merged box while its old one still exists
        s += &format!(
            ", {:.2} GB after the stars' finest boxes merge into one of {}³ (about {:.2} GB at the merger itself, while the old boxes still exist)",
            gb(m + extra),
            crate::mesh::refinement_tree::merged_points_at_most(g.chain_points),
            gb(peak.unwrap_or(m) + extra)
        );
    }
    // the failure ring, once a horizon exists: the finest boxes (one per star with chains, before they merge)
    let (fine_n, fine_boxes) = match g.chains_from {
        Some(c) if c < g.levels => (g.chain_points, n_punct.max(1)),
        _ => (g.points_of_level(g.levels - 1), 1),
    };
    let ring = (refined_fluid::gpu_ring_doubles(rf.evolution.cowling, fine_n, fine_boxes) * 8.0) as u64;
    s += &format!("; {:.2} GB more with the failure ring kept once a horizon exists (switched off, with a line in the log, if the card lacks it)", gb(ring));
    let mem = &rf.device.memory;
    if mem.ram_expansion {
        let (budget, whose) = match mem.budget {
            Some(b) => (b, "the run file's memory_budget_gb".to_string()),
            None => (mem.budget_for(CARD_BYTES - extra), "a 24 GB card (24 GiB) less its context, the table and 1 GB; at run time its free memory decides".to_string()),
        };
        let names = ["at the start", "after the merger"];
        for (k, (b, sh)) in bytes.iter().enumerate() {
            s += &format!("; {} with {} (planned for {whose})", names[k], plan(b, *sh, budget).describe());
        }
    }
    s
}

/// The memory of the card `roemer check` plans for without a budget: an RTX 4090's 24 GiB.
const CARD_BYTES: u64 = 24 * 1024 * 1024 * 1024;

/// What `roemer check` checks without setting up the initial data: [`validate`], the stars' places, the boxes'
/// layout (allocated, not filled: call it only when [`memory_estimate_gb`] fits the machine) and the punctures'
/// places relative to the grid points. [`build`] checks all of that and the initial data themselves.
pub fn check_layout(rf: &RunFile) -> crate::Result<()> {
    check_layout_in(rf, builtin()).or_kind(crate::Error::run_file)
}

/// [`check_layout`] with the pieces of `reg`.
pub(crate) fn check_layout_in(rf: &RunFile, reg: &Registry) -> crate::Result<()> {
    validate_in(rf, reg)?;
    if refined_fluid_run(rf) {
        refined_fluid::check_stars(rf)?;
    }
    punctures_placed(rf, &layout_in(rf, reg)?).map_err(Into::into)
}

/// The punctures' places on the boxes of `r` for a run of `rf` ([`punctures_off_grid`], with the near-point limit
/// where the initial lapse is 1 at the punctures: `[gauge] initial = "one"`; the XCTS solve's own lapse is not).
pub(crate) fn punctures_placed(rf: &RunFile, r: &RefinedTree) -> Result<(), String> {
    let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
    match &rf.initial_data {
        InitialDataSpec::Punctures(..) => punctures_off_grid(r, &rf.initial_data.puncture_positions(), Some(lapse)),
        InitialDataSpec::Xcts(spec) if spec.star.is_none() => punctures_off_grid(r, &rf.initial_data.puncture_positions(), xcts_gauge(spec, lapse)),
        _ => Ok(()),
    }
}

/// What `roemer check` reports: levels, points, memory, observers.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn describe(rf: &RunFile) -> String {
    describe_in(rf, builtin())
}

/// [`describe`] with the pieces of `reg`: an extension's initial data and tables add their lines.
pub(crate) fn describe_in(rf: &RunFile, reg: &Registry) -> String {
    if crate::spacetime::cosmology::run::is_cosmological(rf) {
        return crate::spacetime::cosmology::run::describe(rf);
    }
    let g = &rf.grid;
    let n_punct = follow_positions_in(rf, reg).map_or(0, |p| p.len());
    let pts = total_points(rf, reg);
    let mut s = format!(
        "{} level(s) of {}³, spacing {:.4} … {:.4}, half-width {:.3} … {:.3}, {:.3} M points, about {:.2} GB",
        g.levels,
        g.points,
        g.spacing,
        g.spacing / (1u64 << (g.levels - 1)) as f64,
        (g.points - 1) as f64 / 2.0 * g.spacing,
        (g.points - 1) as f64 / 2.0 * g.spacing / (1u64 << (g.levels - 1)) as f64,
        pts as f64 / 1e6,
        // about nine copies of the 22 fields per point (state, RK4 stages, the parent states for the bands), and of
        // the matter's fields on the boxes when an extension supplies matter
        pts as f64 * fields_per_point(rf, reg) * 8.0 * 9.0 / 1e9
    );
    if let Some(c) = g.chains_from {
        if g.common_points != g.points {
            let h = g.spacing / (1u64 << (c - 1)) as f64;
            s += &format!("; level {c} (the common region) {}³, half-width {:.3}", g.common_points, (g.common_points - 1) as f64 / 2.0 * h);
        }
        s += &format!("; levels {}.. one box of {}³ per {}", c + 1, g.chain_points, if rf.initial_data.is_star() { "star" } else { "puncture" });
    }
    if refined_fluid_run(rf) {
        // the fluid on the cells of every box: conserved and primitive variables, the cells' metric, Runge–Kutta
        // states, face fluxes and flux registers (refined_fluid::FLUID_DOUBLES_PER_CELL doubles per cell)
        s += &format!(
            "; fluid on every box (cell-centred, refluxing at the level interfaces{}): about {:.2} GB more",
            if rf.evolution.cowling { ", Cowling" } else { ", coupled to Z4c" },
            pts as f64 * refined_fluid::FLUID_DOUBLES_PER_CELL * 8.0 / 1e9
        );
        if rf.evolution.mhd.is_some() {
            s += &format!("; magnetic field about {:.2} GB more", pts as f64 * refined_fluid::MHD_DOUBLES_PER_POINT * 8.0 / 1e9);
        }
        if rf.device.is_gpu() {
            s += &gpu_memory_line(rf, reg, n_punct);
        }
    }
    if let Some(a) = &g.adaptive {
        let st = &a.settings;
        s += &format!(
            "; adaptive: levels {}.. rebuilt every {} coarse steps ({:?} > {}, up to {} boxes per level{}), so the points above are those of the initial layout",
            st.from + 1,
            a.regrid_every,
            st.criterion,
            st.threshold,
            st.max_boxes,
            if a.puncture_points > 0 { format!(", {}³ around each puncture", a.puncture_points) } else { String::new() }
        );
    }
    if !rf.initial_data.eos_is_here() {
        s += "; equation of state: a table that is not here";
    } else if let Some(eos) = rf.initial_data.fluid_eos() {
        s += &format!("; equation of state: {}", eos.describe());
    }
    if let Some(m) = &rf.evolution.mhd {
        let f = &m.field;
        let amp = match (f.a_b, f.b_max, f.e_mag) {
            (Some(a), _, _) => format!("A_b = {a:e}"),
            (None, Some(b), _) => format!("A_b such that max |B| = {b:e} ({:.3e} G)", b * crate::hydro::mhd::B_UNIT_GAUSS),
            (None, None, Some(e)) => format!("A_b such that E_mag = {e:e} ({:.3e} erg)", e * crate::hydro::mhd::ENERGY_UNIT_ERG),
            _ => "B = 0".into(),
        };
        let xi = m.xi.unwrap_or(1.5 / (rf.evolution.courant * g.spacing));
        s += &format!(
            "; magnetic field (ideal GRMHD, vector potential on staggered edges, generalized Lorenz gauge xi = {xi:.4}, HLLE): A_phi = A_b varpi^2 max(P - P_cut, 0)^{} about each star, P_cut = {} of the central pressure, {amp}",
            f.n_s, f.p_cut
        );
        if m.outer == crate::hydro::mhd::OuterPotential::Gradient {
            s += "; outer boundary of the vector potential continued as a gradient (a_outer = \"gradient\")";
        }
    }
    if rf.gauge.params.impose_algebraic_constraints {
        s += "; det(conformal metric) = 1 and trace(conformal A) = 0 imposed after every step";
    }
    if rf.gauge.params.ricci_gamma == crate::spacetime::z4c::RicciGamma::FromMetric {
        s += "; conformal Ricci tensor with the Gamma computed from the metric (ricci_gamma = \"from_metric\")";
    }
    if rf.gauge.params.dissipation_weight == crate::spacetime::dissipation_weight::DissipationWeight::SqrtChi {
        s += "; dissipation times sqrt(chi) at each point";
    }
    if rf.evolution.outer_edge == crate::spacetime::z4c_grid::OuterEdge::Sommerfeld {
        s += "; the Sommerfeld condition alone at the outer edge ([boundary] kind = \"sommerfeld\")";
    }
    if rf.evolution.outer_edge_fall_off != 1.0 {
        s += &format!("; the interior's rate at the outer edge falls off with the power {} ([boundary] fall_off)", rf.evolution.outer_edge_fall_off);
    }
    if rf.evolution.join_order != Default::default() {
        s += &format!("; finer boxes filled from their parents with {} points per axis (join_order = {})", rf.evolution.join_order.points(), rf.evolution.join_order.points());
    }
    let edges = rf.evolution.join_edges;
    if edges.uncopied != crate::mesh::join::Edges::default().uncopied {
        s += &format!("; coarser points inside a finer box take its values from its point {} on (join_uncopied = {})", edges.copied_from(), edges.uncopied);
    }
    if edges.refill {
        s += "; the edges of finer boxes filled again after that (join_refill = true)";
    }
    let dt = rf.evolution.courant * g.spacing;
    let end = crate::run::clock::end_beside(rf.evolution.t_end, 0.0, dt).map_or(String::new(), |e| format!("; the run ends at t = {e}"));
    s += &format!("; t_end {}, dt {dt}{end}; observers: {}", rf.evolution.t_end, rf.observe.iter().map(|o| o.kind.as_str()).collect::<Vec<_>>().join(", "));
    // the disk space of 3D output (boxes as laid out at the start)
    let boxes: Vec<(usize, usize)> = (0..g.levels)
        .flat_map(|l| match g.chains_from {
            Some(c) if l >= c => vec![(l, g.chain_points); n_punct.max(1)],
            _ => vec![(l, g.points_of_level(l))],
        })
        .collect();
    let star = rf.initial_data.is_star();
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind != "fields" {
            continue;
        }
        if let Ok(spec) = crate::analysis::fields_output::FieldsSpec::parse(o, g.levels, star) {
            let (bytes, n) = crate::analysis::fields_output::disk_estimate(&spec, &boxes, o.every, rf.evolution.t_end);
            s += &format!(
                "; 3D output (observer {}): about {:.1} MB per output × {n} outputs = {:.2} GB",
                i + 1,
                bytes / 1e6,
                bytes * n as f64 / 1e9
            );
        }
    }
    if let InitialDataSpec::Lorene(spec) = &rf.initial_data {
        let gauge = if spec.gauge_from_data { "lapse and shift from the data set" } else { "standard initial gauge ([gauge] initial, zero shift)" };
        s += &match crate::initial_data::lorene::LoreneData::read(std::path::Path::new(&spec.file)) {
            Ok(d) => format!("; initial data: {}; ideal gas with that Γ in the evolution, ρ_max = {:.4e}, atmosphere {:e}; {gauge}", d.describe(), d.rho_max(), spec.rho_atm),
            Err(e) => format!("; initial data: imported from LORENE ({e})"),
        };
    }
    if let InitialDataSpec::Xcts(x) = &rf.initial_data {
        let objects = match &x.star {
            Some(st) if st.eos.is_none() => format!("a TOV star (K = {}, Gamma = {}, rho_c = {}) as the matter source", st.k, st.gamma, st.rho_c),
            Some(st) => format!("a TOV star (rho_c = {}, its equation of state below) as the matter source", st.rho_c),
            None => format!(
                "{} black hole(s) as punctures with Bowen–York momenta and spins, lapse {} at the punctures",
                x.black_holes.len(),
                x.lapse_at_puncture
            ),
        };
        s += &format!(
            "; initial data: extended conformal thin sandwich (flat conformal metric, K = 0, maximal slicing), {objects}, Ω = {:?}; Newton–Krylov (BiCGSTAB + multigrid) to {:e}{}; initial lapse and shift {}",
            x.omega,
            x.tolerance,
            if x.star.is_none() && g.levels > 1 { ", level by level with boundary values from the parent" } else { "" },
            if x.solved_gauge { "from the solve" } else { "standard ([gauge] initial, zero shift)" }
        );
    }
    match reg.initial_data_of(rf) {
        Ok(Some(d)) => {
            s += &format!("; initial data: {}", d.describe());
            if let Ok(Some(m)) = reg.matter_of(rf) {
                s += &format!("; matter on every box: {} ({} fields)", m.name(), m.field_names().len());
            }
        }
        Ok(None) => {}
        Err(e) => s += &format!("; initial data: {e}"),
    }
    match reg.physics_of(rf) {
        Ok(ps) => {
            for (name, p) in ps {
                s += &format!("; [{name}]: {}", p.describe());
                let m = p.memory_doubles_per_point();
                if m > 0.0 {
                    s += &format!(", about {:.2} GB more", pts as f64 * m * 8.0 / 1e9);
                }
            }
        }
        Err(e) => s += &format!("; {e}"),
    }
    s
}

/// How [`run_with`] runs: checkpointing, the GPU backend a program supplies, a research project's refinement tagger.
/// Built from [`RunOptions::default`] with the setters (the struct is `#[non_exhaustive]`: fields may be added
/// without breaking callers):
///
/// ```
/// use roemer_core::run::runner::RunOptions;
/// let opts = RunOptions::default().checkpoint_minutes(30.0).stop_after_steps(Some(100));
/// assert_eq!(opts.checkpoint_minutes, Some(30.0));
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct RunOptions {
    /// Minutes between checkpoints, in the place of the run file's `[checkpoint] minutes` (written atomically to
    /// `<out>/checkpoints/<name>.ckpt`, the previous one kept as `.prev`); a run started again resumes from it.
    pub checkpoint_minutes: Option<f64>,
    /// Stop (with a checkpoint) after this many coarse steps, counted from the start of the run also when it resumes:
    /// for tests of stop and resume.
    pub stop_after_steps: Option<usize>,
    /// The GPU backend for `[device] kind = "gpu"` ([`Backend`]), supplied by a program that links the GPU
    /// crate (`roemer`: `roemer_gpu::GpuBackend`).
    pub backend: Option<std::sync::Arc<dyn Backend>>,
    /// Tags for adaptive refinement (`[grid.adaptive]`) set by a research project or a matter model,
    /// added to the criterion's and the punctures'.
    pub tagger: Option<SharedTagger>,
    /// Branch from this checkpoint of another run (`roemer run --from CHECKPOINT FILE`): the state at the
    /// checkpoint's time with this run file's numerics (the state's identity equal); a fresh output from that time
    /// on. Only when the run has no checkpoint of its own (else it resumes from that one). Every system.
    pub branch_from: Option<std::path::PathBuf>,
    /// The pieces of run files this program knows ([`crate::run::registry`]): `None`, the built-in ones; a program with
    /// extensions passes the registry it parsed the file with ([`crate::run::runfile::parse_with`]).
    pub registry: Option<std::sync::Arc<Registry>>,
}

impl Default for RunOptions {
    fn default() -> Self {
        Self { checkpoint_minutes: None, stop_after_steps: None, backend: None, tagger: None, branch_from: None, registry: None }
    }
}

impl RunOptions {
    /// Minutes between checkpoints, whatever the run file says.
    pub fn checkpoint_minutes(mut self, m: f64) -> Self {
        self.checkpoint_minutes = Some(m);
        self
    }
    /// Stop with a checkpoint before this step.
    pub fn stop_after_steps(mut self, k: Option<usize>) -> Self {
        self.stop_after_steps = k;
        self
    }
    /// The GPU backend.
    pub fn backend(mut self, b: std::sync::Arc<dyn Backend>) -> Self {
        self.backend = Some(b);
        self
    }
    /// Tags for adaptive refinement.
    pub fn tagger(mut self, t: SharedTagger) -> Self {
        self.tagger = Some(t);
        self
    }
    /// Branch from this checkpoint.
    pub fn branch_from(mut self, p: Option<std::path::PathBuf>) -> Self {
        self.branch_from = p;
        self
    }

    /// The registry of a program with extensions.
    pub fn registry(mut self, r: std::sync::Arc<Registry>) -> Self {
        self.registry = Some(r);
        self
    }

    /// The registry the run uses: [`Self::registry`], else the built-in one.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn pieces(&self) -> &Registry {
        self.registry.as_deref().unwrap_or_else(|| Registry::builtin())
    }

    /// The backend for `[device] kind = "gpu"`, or the error that this program has none.
    pub(crate) fn gpu(&self) -> crate::Result<&dyn Backend> {
        self.backend.as_deref().ok_or_else(|| crate::Error::device("[device] kind = \"gpu\": this program has no GPU stepper (use roemer)"))
    }
}

/// The GPU backend of the runner: makes the stepper of each system from the processor objects
/// (the state to start from) and the run file. A program that links a GPU crate passes one in
/// [`RunOptions::backend`]; the results are computationally equivalent to the processor's.
pub trait Backend: Send + Sync + std::fmt::Debug {
    /// Called before the initial data are computed: a backend for this run alone, if it needs one (cards of another
    /// computer, which must answer before hours are spent on the data); it is dropped when the run ends.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn for_run(&self, _rf: &RunFile, _log: &mut dyn FnMut(&str)) -> crate::Result<Option<std::sync::Arc<dyn Backend>>> {
        Ok(None)
    }
    /// Called next, still before the initial data: an error if the run cannot fit the memory there is, with what it needs and what is
    /// free; through `log`, a warning if it may not fit. `reg`: the pieces of the run.
    fn room_for(&self, _rf: &RunFile, _reg: &Registry, _log: &mut dyn FnMut(&str)) -> crate::Result<()> {
        Ok(())
    }
    /// A star on one level: the fluid alone on the fixed spacetime (`[evolution] cowling`) or coupled to Z4c.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn star(&self, fz: &crate::hydro::fluid3d::FluidZ4c, rf: &RunFile) -> crate::Result<Box<dyn StarStepper>>;
    /// A vacuum tree (black holes, flat runs): one box per level or chains of boxes.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn tree(&self, r: &RefinedTree, rf: &RunFile) -> crate::Result<Box<dyn RefinedStepper>>;
    /// Stars on refined levels.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn fluid_tree(&self, ft: &crate::hydro::fluid_tree::FluidTree, rf: &RunFile) -> crate::Result<Box<dyn RefinedFluidStepper>>;
    /// A radiation universe on a periodic box.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn cosmology(&self, _ev: &crate::spacetime::cosmology::CosmoEvolver, _rf: &RunFile) -> crate::Result<Box<dyn crate::spacetime::cosmology::CosmoStepper>> {
        Err(crate::Error::device("[device] kind = \"gpu\": this GPU backend has no cosmological stepper"))
    }
}

/// A [`RefinementTagger`] shared with the runner ([`RunOptions::tagger`]).
#[derive(Clone)]
pub struct SharedTagger(pub std::sync::Arc<dyn RefinementTagger>);

impl std::fmt::Debug for SharedTagger {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "SharedTagger")
    }
}

/// A star evolved elsewhere than in the processor objects (on the GPU), computationally equivalent to them.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub trait StarStepper {
    /// One TVD RK3 step (coupled, or the fluid alone for a Cowling run).
    fn step(&mut self, dt: f64) -> crate::Result<()>;
    /// Copy the current state into the processor objects (grid and fluid), for observers and
    /// checkpoints.
    fn download_into(&mut self, fz: &mut crate::hydro::fluid3d::FluidZ4c) -> crate::Result<()>;
    /// Whether the fluid's excision has acted since the stepper was made, as `Fluid3d::excised`.
    fn excised(&self) -> bool;
    /// Set the radius of the excised region, as `Fluid3d::excision_radius`.
    fn set_excision_radius(&mut self, r: f64);
}

/// A refined hierarchy evolved elsewhere than in the processor objects (on the GPU), computationally equivalent
/// to them. The runner copies back only what it needs: the shift around the punctures before and after every step,
/// level 0 at every step when a Ψ₄ flux is accumulated, everything for observers and checkpoints.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub trait RefinedStepper {
    /// One coarse step (finer levels take 2^l steps), as `RefinedTree::step`.
    fn step(&mut self, dt: f64, params: &crate::spacetime::z4c::Z4cParams, eps_ko: f64) -> crate::Result<()>;
    /// Copy the whole state into `r` (fields of every box, time, time history).
    fn download_into(&mut self, r: &mut RefinedTree) -> crate::Result<()>;
    /// Copy the fields of the boxes of level `l` into `r.levels[l]`.
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> crate::Result<()>;
    /// Copy the shift β^i of every box into `r` (the other fields stay as they are).
    fn download_shift(&mut self, r: &mut RefinedTree) -> crate::Result<()>;
    /// [`Self::download_into`] for observers, which do not read the time histories: they may be left stale until
    /// [`Self::download_history`].
    fn download_state(&mut self, r: &mut RefinedTree) -> crate::Result<()> {
        self.download_into(r)
    }
    /// The time histories into `r`, if [`Self::download_state`] leaves them out.
    fn download_history(&mut self, _r: &mut RefinedTree) -> crate::Result<()> {
        Ok(())
    }
    /// Copy what [`RefinedTree::shift_at`] reads for each of `points` into `r`; every other value of the shift in
    /// `r` may be left without meaning.
    fn download_shift_near(&mut self, r: &mut RefinedTree, _points: &[[f64; 3]]) -> crate::Result<()> {
        self.download_shift(r)
    }
    /// What the run's log says of the cards and the boxes on them; None: nothing beyond "on the GPU".
    fn describe(&self) -> Option<String> {
        None
    }
    /// Replace the state by `r`'s (after moving or merging boxes on the processor).
    fn upload_from(&mut self, r: &RefinedTree) -> crate::Result<()>;
    /// Move the boxes of levels `from`.. toward `target` as `r.follow_to(from, target)` would, keeping `r`'s
    /// layout (centres, parents, time history) in step; `r`'s fields may be left stale (the runner downloads
    /// before it reads them). Returns whether anything moved. This default goes through the processor:
    /// download everything, follow there, upload everything.
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> crate::Result<bool> {
        self.download_into(r)?;
        let changed = r.follow_to(from, target)?;
        self.upload_from(r)?;
        Ok(changed)
    }
    /// Regrid with `regrid` (an adaptive run: [`RefinedTree::regrid`] with the run's tags) as on the processor:
    /// download everything, regrid `r`, upload when the layout changed. The default goes through the
    /// processor, so the result is computationally equivalent to the processor's; it costs a whole-state download every
    /// regrid and an upload when the boxes change.
    fn regrid(&mut self, r: &mut RefinedTree, regrid: &mut dyn FnMut(&mut RefinedTree) -> crate::Result<crate::mesh::refinement_tree::RegridReport>) -> crate::Result<crate::mesh::refinement_tree::RegridReport> {
        self.download_into(r)?;
        let report = regrid(r)?;
        if report.changed {
            self.upload_from(r)?;
        }
        Ok(report)
    }
}


/// Stars on refined levels (a [`crate::hydro::fluid_tree::FluidTree`]) evolved elsewhere than in the processor
/// objects (on the GPU), computationally equivalent to them. The runner copies back what it needs: every cell's D and ρ
/// after every step when the stars are tracked (their centres of rest mass are summed on the processor, in its
/// order), everything for observers and checkpoints; box moves go through the processor objects.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub trait RefinedFluidStepper {
    /// A line for the run's log on the cards it uses, if there is something to say.
    fn describe(&self) -> Option<String> {
        None
    }
    /// One coarse step (finer levels take 2^l steps), as `FluidTree::step`.
    fn step(&mut self, dt: f64) -> crate::Result<()>;
    /// Copy the whole state into `ft` (every box's spacetime, time history, conserved and primitive variables, the
    /// time); its layout must be the stepper's.
    fn download_into(&mut self, ft: &mut crate::hydro::fluid_tree::FluidTree) -> crate::Result<()>;
    /// Copy only D and ρ of every cell (`u[·][0]`, `q[·][0]`) into `ft`, for `FluidTree::centre_of_mass`; the
    /// other values of `ft` are left as they were (stale until the next [`Self::download_into`]).
    fn download_density(&mut self, ft: &mut crate::hydro::fluid_tree::FluidTree) -> crate::Result<()>;
    /// Replace the state by `ft`'s (layout included, after boxes moved or merged on the processor).
    fn upload_from(&mut self, ft: &crate::hydro::fluid_tree::FluidTree) -> crate::Result<()>;
    /// Move the boxes of levels `from`.. toward `target` as `ft.follow_to(from, target)` would and keep `ft`'s
    /// layout in step. Returns whether anything moved. This default goes through the processor: when boxes move,
    /// download everything, follow and rebuild the fluids there, upload everything.
    fn follow(&mut self, ft: &mut crate::hydro::fluid_tree::FluidTree, from: usize, target: FollowTarget) -> crate::Result<bool> {
        if !ft.tree.needs_follow_to(from, target) {
            return Ok(false);
        }
        self.download_into(ft)?;
        let changed = ft.follow_to(from, target)?;
        self.upload_from(ft)?;
        Ok(changed)
    }
    /// Whether the fluid's excision has acted on any box since the stepper was made, as `FluidTree::excised`.
    fn excised(&self) -> bool;
    /// Failed recoveries in covered cells reset to the atmosphere so far, as `FluidTree::covered_resets`.
    fn covered_resets(&self) -> u64 {
        0
    }
    /// Failed recoveries in the strong field near a horizon reset to the atmosphere so far, as
    /// `FluidTree::strong_field_resets`.
    fn strong_field_resets(&self) -> u64 {
        0
    }
    /// The rest-mass budget since the start of the run, as `FluidTree::budget` ([`crate::hydro::fluid_budget`]).
    fn budget(&self) -> crate::hydro::fluid_budget::FluidBudget {
        crate::hydro::fluid_budget::FluidBudget::default()
    }
    /// Whether [`Self::budget`] counts the prolongation's fall-back too (`FluidBudget::fell_back`); if not, the run's log
    /// says that it is not counted.
    fn counts_fall_back(&self) -> bool {
        false
    }
    /// A note for the run's log, once (e.g. the failure ring switched off for lack of device memory).
    fn take_note(&mut self) -> Option<String> {
        None
    }
    /// With RAM expansion (`[device] ram_expansion = true`, [`crate::run::residency`]): which boxes stay on the card, and with
    /// `traffic` what was streamed so far, for the run's log; None without RAM expansion.
    fn memory_report(&self, _traffic: bool) -> Option<String> {
        None
    }
    /// Set the hydro-excision of every box, as `FluidTree::set_excision`.
    fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]);
    /// Keep the finest boxes' states after each of their last `depth` fine steps (0: none) for the failure
    /// snapshot, as `FluidTree::ring` ([`crate::hydro::failure::FailureRing`]).
    fn set_failure_ring(&mut self, _depth: usize) {}
    /// The ring's states, oldest first ([`Self::set_failure_ring`]).
    fn failure_ring(&mut self) -> crate::Result<Vec<crate::hydro::failure::BoxState>> {
        Ok(Vec::new())
    }
}


/// The files that `rf` names are on this computer; else every one that is not, with its key.
fn inputs_are_here(rf: &RunFile) -> Result<(), String> {
    let absent = rf.inputs.iter().filter(|f| !Path::new(&f.path).exists()).map(|f| format!("{} = {}: there is no such file", f.key, f.path)).collect();
    crate::run::registry::keys::one_message(absent).map_or(Ok(()), Err)
}

/// The masses of `rf`'s holes and stars as its run would say them ([`crate::run::masses`]): the initial data are set up for it, the
/// fluid of stars too. For `roemer check --data`; empty for a cosmological run and for data that name no bodies.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn initial_masses(rf: &RunFile, reg: &Registry) -> crate::Result<Vec<Mass>> {
    if crate::spacetime::cosmology::run::is_cosmological(rf) {
        return reg.build(rf).map(|_| Vec::new());
    }
    if !rf.initial_data.is_star() {
        return reg.build_with_masses(rf).map(|b| b.1);
    }
    // (what an extension's table refuses on the filled boxes)
    reg.build(rf)?;
    if refined_fluid_run(rf) {
        return refined_fluid::masses(rf, reg).or_kind(crate::Error::initial_data);
    }
    crate::run::systems::point_star::masses(rf, reg).or_kind(crate::Error::initial_data)
}

/// Run `rf` with checkpoints as it says; see [`run_with`].
pub fn run(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], log: impl FnMut(&str)) -> crate::Result<()> {
    run_with(rf, name, out_dir, attrs, &RunOptions::default(), log)
}

/// What is said of a run before its first step, in its log and by `roemer check`: spheres too near the coarsest level's
/// face, where the shells of `constraints` lie, what a tabulated equation of state lacks, boxes that cannot follow their
/// stars, and a last checkpoint that no run can continue.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn notes_before(rf: &RunFile) -> Vec<String> {
    let mut all: Vec<String> = reach::too_near(rf).into_iter().map(|w| format!("warning: {w}")).collect();
    if !crate::spacetime::cosmology::run::is_cosmological(rf) {
        all.extend(reach::cut_shells(rf).into_iter().map(|w| format!("note: {w}")));
    }
    let eos = match &rf.initial_data {
        InitialDataSpec::Tov { eos, .. } | InitialDataSpec::Stars { eos, .. } => eos.clone(),
        d => d.imported().and_then(|x| x.fuka).and_then(|f| f.eos),
    };
    if let Some(crate::hydro::eos::Eos::Tabulated(t)) = eos.filter(|e| e.table.is_some()).and_then(|e| e.build().ok()) {
        all.extend(t.table.without_equilibrium().map(|w| format!("warning: {w}")));
    }
    // bodies of a field that has no tracking density (Proca stars; a fluid is followed by its rest mass): nothing says where they are, so their boxes stay (an
    // extension's own data are not known here)
    let unfollowed = || !rf.initial_data.is_star() && Registry::builtin().initial_data_of(rf).ok().flatten().is_some_and(|d| !d.positions().is_empty() && d.tracking_density(&[0.0; 64]).is_none());
    if (rf.grid.chains_from.is_some() || rf.observe.iter().any(|o| o.kind == "track")) && rf.initial_data.puncture_positions().is_empty() && unfollowed() {
        all.push("warning: these stars cannot be followed: the boxes of [grid.chains] stay where they are built, also when a star moves out of them, and the observer track writes no positions".into());
    }
    if rf.evolution.keep_last_checkpoint && crate::spacetime::cosmology::run::is_cosmological(rf) {
        all.push("warning: [checkpoint] keep_last: the checkpoint is kept, but a universe cannot be continued from it (roemer run --from) yet".into());
    }
    all
}

/// Run `rf`, writing `out_dir/<name>.h5`; resumes from `out_dir/checkpoints/<name>.ckpt` if a
/// checkpoint of the same run file exists (written on either device), and removes it
/// when the run is complete. The error says its kind ([`crate::Error`]): the initial data, the checkpoint, the GPU,
/// the output, or a failure while evolving ([`crate::Error::Numerics`]).
pub fn run_with(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> crate::Result<()> {
    inputs_are_here(rf).map_err(crate::Error::run_file)?;
    if let Some(e) = crate::run::cards::refusal(rf) {
        return Err(crate::Error::run_file(e));
    }
    crate::run::coarse_holes::warnings(rf).iter().chain(&crate::run::known_limits::warnings(rf)).chain(&crate::run::wave_marks::expected(rf)).for_each(|w| log(&format!("{name}: {w}")));
    let mut own = None;
    if rf.device.is_gpu() {
        let note = &mut |l: &str| log(&format!("{name}: {l}"));
        own = opts.gpu()?.for_run(rf, note)?;
        if let Some(b) = own.as_deref().or(opts.backend.as_deref()) {
            b.room_for(rf, opts.pieces(), note)?;
        }
    }
    let with_own;
    let opts = match own {
        Some(b) => {
            with_own = opts.clone().backend(b);
            &with_own
        }
        None => opts,
    };
    for w in notes_before(rf) {
        log(&format!("{name}: {w}"));
    }
    if crate::spacetime::cosmology::run::is_cosmological(rf) {
        return crate::spacetime::cosmology::run::run(rf, name, out_dir, attrs, opts, &mut log);
    }
    if rf.initial_data.is_star() {
        // one level (`tov`, `xcts` with a star): the vertex-centred fluid; refined levels or `stars`: the cell-centred
        // fluid on every box (roadmap 5f)
        if refined_fluid_run(rf) {
            return refined_fluid::run_refined_fluid(rf, name, out_dir, attrs, opts, log);
        }
        return crate::run::systems::point_star::run(rf, name, out_dir, attrs, opts, &mut log);
    }
    crate::run::systems::vacuum_tree::run(rf, name, out_dir, attrs, opts, &mut log)
}

#[cfg(test)]
mod tests {
    use crate::run::observers::holes::CommonSearch;
    use super::*;

    /// The check of an XCTS star: every solution with the rescaled sources passes, also with about four points to the radius; the other solution,
    /// which physical sources give for a compact star, is refused with the two conformal factors.
    #[test]
    fn a_wrong_xcts_star_is_refused() {
        use crate::initial_data::xcts::{solve, TovMatter, XctsGrid, XctsMatter, XctsOptions, XctsProblem};
        struct Physical<'a>(&'a crate::hydro::fluid3d::Tov);
        impl XctsMatter for Physical<'_> {
            fn sources(&self, x: [f64; 3]) -> [f64; 5] {
                let q = self.0.at(x).1;
                [self.0.energy_density(q[0], q[4]), 3.0 * q[4], 0.0, 0.0, 0.0]
            }
        }
        let largest = |sol: &crate::initial_data::xcts::XctsSolution, tov: &crate::hydro::fluid3d::Tov| {
            let c = |i: usize| crate::spacetime::boundary::coord(i, sol.n, sol.h);
            (0..sol.n.pow(3)).map(|p| (sol.at_index(p).psi / tov.at([c(p / (sol.n * sol.n)), c(p / sol.n % sol.n), c(p % sol.n)]).0 .0[0].powf(0.25) - 1.0).abs()).fold(0.0, f64::max)
        };
        for rho_c in [3.4e-3, 7.993e-3] {
            let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, rho_c);
            let solved = |m: &dyn XctsMatter, per_radius: f64| {
                let h = tov.radius_isotropic / per_radius;
                solve(&XctsProblem { matter: Some(m), ..Default::default() }, &XctsGrid::new(25, h, [0.0; 3]), &XctsOptions::default()).unwrap()
            };
            let sol = solved(&TovMatter(&tov), 4.0);
            println!("rho_c = {rho_c}, 4 points to the radius: ψ within {:.2e}", largest(&sol, &tov));
            is_the_star(&sol, &tov).unwrap();
            let other = solved(&Physical(&tov), 9.0);
            println!("rho_c = {rho_c}, physical sources: ψ within {:.2e}", largest(&other, &tov));
            assert!(is_the_star(&other, &tov).unwrap_err().contains("not the star asked for"));
        }
    }

    /// A small single-black-hole run file runs end to end and writes every observer.
    #[test]
    fn runs_a_small_puncture_file() {
        let text = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.4
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.2
level = 2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "horizon"
every = 0.4
body = 1
r0 = 0.55
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "adm"
every = 0.4
radius = 3.0
"#;
        let rf = crate::run::runfile::parse(text).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_runner_{}", std::process::id()));
        run(&rf, "bh", &dir, &[("run_file", text)], |_| {}).unwrap();
        let o = RunOutput::read(&dir.join("bh.h5")).unwrap();
        assert_eq!(o.series("constraints").unwrap().rows.len(), 3);
        let h = &o.series("horizon").unwrap().rows;
        assert!(h.iter().all(|r| (r[1] - 1.0).abs() < 0.05), "M_irr {h:?}");
        assert_eq!(o.series("track").unwrap().columns, ["t", "x1", "y1", "z1"]);
        assert!(o.attr("result").unwrap().starts_with("completed"));
        assert_eq!(o.attr("run_file"), Some(text));
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Said before the first step: boxes that cannot follow their stars (Proca stars have no tracking density; boson stars have
    /// one), and `keep_last` for a universe, which no run can continue.
    #[test]
    fn boxes_that_stay_and_a_useless_last_checkpoint_are_told() {
        let told = |text: &str| notes_before(&crate::run::runfile::parse(text).unwrap()).join("\n");
        let proca = r#"format = 4
defaults = "0.17"
system = "proca"
[grid]
spacing = 4.0
points = 33
levels = 3
[grid.chains]
first_level = 3
common_points = 41
points = 25
[initial_data]
kind = "proca_star"
[[initial_data.star]]
frequency = 0.9
position = [-17.0, 0.0, 0.0]
velocity = [0.0, 0.4, 0.0]
[[initial_data.star]]
frequency = 0.9
position = [17.0, 0.0, 0.0]
velocity = [0.0, -0.4, 0.0]
[gauge]
eta = 0.25
[evolution]
t_end = 30.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 5.0
[[observe]]
kind = "track"
every = 5.0
[[observe]]
kind = "fields"
every = 30.0
fields = ["abs_phi"]
"#;
        assert!(told(proca).contains("cannot be followed"), "{}", told(proca));
        let still = proca.replace("first_level = 3\n", "").replace("[grid.chains]\ncommon_points = 41\npoints = 25\n", "").replace("[[observe]]\nkind = \"track\"\nevery = 5.0\n", "");
        assert!(!told(&still).contains("cannot be followed"), "{}", told(&still));
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../benchmarks/runs/several_cards/universe_tiny.toml");
        let Ok(universe) = std::fs::read_to_string(root) else { return };
        assert!(!told(&universe).contains("keep_last"));
        assert!(told(&format!("{universe}\n[checkpoint]\nkeep_last = true\n")).contains("cannot be continued from it"));
    }

    /// A puncture whose horizon does not fit (review 5.4: mass 100 in a box of half-width 8), or is larger than the
    /// finest box around it, is refused; so is, with the initial lapse 1, a puncture closer than half a cell to a grid
    /// point of the finest box holding it (review 5.2: (0.03, 0.02, 0.01) at h = 0.125 crashed), while half a cell
    /// away along each axis, or the pre-collapsed lapse, is accepted. `check_layout` checks all of it without the
    /// initial data.
    #[test]
    fn punctures_that_cannot_work_are_refused() {
        let file = |pos: &str, mass: f64, lapse: &str| {
            format!(
                "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = {mass:?}\nposition = {pos}\n[gauge]\ninitial = \"{lapse}\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n"
            )
        };
        let check = |pos: &str, mass: f64, lapse: &str| check_layout(&crate::run::runfile::parse(&file(pos, mass, lapse)).unwrap());
        let e = check("[0.03, 0.02, 0.01]", 1.0, "one").unwrap_err();
        println!("{e}");
        assert!(e.contains("0.30 cells from a grid point of level 3") && e.contains("pre_collapsed"), "{e}");
        check("[0.03, 0.02, 0.01]", 1.0, "pre_collapsed").unwrap();
        check("[0.0625, 0.0625, 0.0625]", 1.0, "one").unwrap();
        assert!(check("[0.0, 0.0, 0.0]", 1.0, "pre_collapsed").unwrap_err().contains("lies on a grid point"));
        let e = check("[0.0625, 0.0625, 0.0625]", 100.0, "one").unwrap_err();
        assert!(e.contains("does not fit in the domain (half-width 8.000"), "{e}");
        // finest box: half-width 16 × 0.125 = 2; a horizon of radius 2.5 is larger
        let e = check("[0.0625, 0.0625, 0.0625]", 5.0, "one").unwrap_err();
        assert!(e.contains("larger than the finest box around it (level 3, half-width 2.000)"), "{e}");
    }

    /// A puncture outside every box is reported, not a panic (`try_track`; the runner then ends with a message and
    /// its output, review 5.2).
    #[test]
    fn a_puncture_outside_every_box_is_reported() {
        let rf = crate::run::runfile::parse("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n").unwrap();
        let r = build(&rf).unwrap();
        assert_eq!(r.try_track([0.1, 0.0, 0.0], 0.1), Some([0.1, 0.0, 0.0]));
        assert_eq!(r.try_track([-12530.0, 0.0, 0.0], 0.1), None);
    }

    /// `check` without the data: the memory estimate is the one `describe` prints.
    #[test]
    fn the_memory_estimate_is_what_check_reports() {
        let rf = crate::run::runfile::parse("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 41\nlevels = 2\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n").unwrap();
        let gb = memory_estimate_gb(&rf);
        assert!((gb - 2.0 * 41f64.powi(3) * 22.0 * 8.0 * 9.0 / 1e9).abs() < 1e-12);
        assert!(describe(&rf).contains(&format!("about {gb:.2} GB")));
    }

    /// The run files of this module's ignored tests (`--ignored`, minutes each) are accepted as they are: read and
    /// checked as `roemer check` does, so a change of the run-file format cannot leave them unable to start unseen
    /// (review 1.4: the refined collapse test's keys under `[evolution]` after they moved to `[fluid]`).
    #[test]
    fn the_ignored_tests_run_files_are_accepted() {
        for text in [COLLAPSE_RUN, BSSN_PUNCTURE_RUN] {
            let rf = crate::run::runfile::parse(text).unwrap_or_else(|e| panic!("{e}\n{text}"));
            check_layout(&rf).unwrap_or_else(|e| panic!("{e}\n{text}"));
        }
    }

    /// The run file of the ignored test `a_collapse_continues_past_horizon_formation` (parsed by a quick test, so that it cannot rot unseen).
    const COLLAPSE_RUN: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.25
points = 49
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.05
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 60.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.5
"#;

    /// A collapse continues past the formation of the black hole (14 Dec 2026): the unstable star with an inward
    /// kick 0.05·r/R at h = 0.25 (the unstable-star reproduction's collapse_vm005_h025 on the processor) used to stop at t = 54.3 with
    /// NaN fluxes next to the puncture. With the hydro-excision (default [fluid] excision_lapse = 0.2, inside the
    /// apparent horizon) it runs on; the horizon first found at t = 41 is the one from before (the excision acts
    /// only after it), and the black hole's mass settles. About 20 minutes with 6 threads.
    #[test]
    #[ignore = "about 20 minutes; run with --ignored"]
    fn a_collapse_continues_past_horizon_formation() {
        let text = COLLAPSE_RUN;
        let rf = crate::run::runfile::parse(text).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_collapse_{}", std::process::id()));
        let mut log = Vec::new();
        run(&rf, "collapse", &dir, &[], |l| log.push(l.to_string())).unwrap();
        let o = RunOutput::read(&dir.join("collapse.h5")).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!(o.attr("result"), Some("completed to t = 60"));
        let note = o.attr("fluid_excision").expect("the excision acted");
        println!("{note}");
        assert!(note.starts_with("fluid held at the atmosphere where α < 0.2 inside the apparent horizon") && note.ends_with("from t = 41"), "{note}");
        assert!(log.iter().any(|l| l.ends_with(note)));
        let hz = &o.series("horizon").unwrap().rows;
        let first = hz.iter().find(|r| r[1].is_finite()).unwrap();
        let last = hz.last().unwrap();
        println!("horizon first at t = {} (M_irr {}), at t = {}: M_irr {}, rest mass outside {:e}", first[0], first[1], last[0], last[1], last[4]);
        // the first horizon as before the excision existed (the same run without it, 14 Dec 2026: t = 41,
        // M_irr 1.262019; it then stopped at t = 54.3125)
        assert_eq!(first[0], 41.0);
        assert!((first[1] - 1.262019).abs() < 2e-6, "{}", first[1]);
        assert!(last[1].is_finite() && (last[1] - 1.4735).abs() < 0.01, "M_irr at t = 60: {}", last[1]);
        assert!(last[4] < 1e-4, "rest mass outside the horizon {}", last[4]);
    }

    /// A TOV star from a run file (0.3 item 4), coupled and Cowling: the fluid observer, its
    /// equilibrium over a short run, and a stop-and-resume computationally equivalent to the straight run.
    #[test]
    fn a_star_from_a_run_file() {
        let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 41
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "constraints"
every = 0.5
r_out = 6.0
[[observe]]
kind = "horizon"
every = 0.5
r0 = 0.5
[[observe]]
kind = "fields"
every = 0.75
fields = ["rho", "press", "vel", "alpha", "H"]
"#;
        let base = std::env::temp_dir().join(format!("nr_star_{}", std::process::id()));
        for cowling in [false, true] {
            let t = if cowling { text.replace("t_end = 1.5", "t_end = 1.5\ncowling = true").replace("[gauge]\neta = 2.0\n", "").replace("[evolution.damping]\nkappa1 = 0.02\n", "") } else { text.to_string() };
            let rf = crate::run::runfile::parse(&t).unwrap();
            let (a, b) = (base.join(format!("straight{cowling}")), base.join(format!("resumed{cowling}")));
            run(&rf, "star", &a, &[], |_| {}).unwrap();
            run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(5), ..Default::default() }, |_| {}).unwrap();
            assert!(b.join("checkpoints/star.ckpt").exists());
            run(&rf, "star", &b, &[], |_| {}).unwrap();
            let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
            let fa = oa.series("fluid").unwrap();
            assert_eq!(fa.columns, ["t", "rho_c", "rho_max", "rest_mass", "alpha_c"]);
            let (rho0, rho1) = (fa.rows[0][1], fa.rows.last().unwrap()[1]);
            assert!((rho1 / rho0 - 1.0).abs() < 0.01, "cowling {cowling}: central density {rho0} -> {rho1}");
            // a stable star has no apparent horizon
            let ha = oa.series("horizon").unwrap();
            assert_eq!(ha.columns, ["t", "M_irr", "mean_radius", "residual", "rest_mass_outside"]);
            assert!(ha.rows.iter().all(|r| r[1].is_nan()));
            for name in ["fluid", "constraints", "horizon"] {
                let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
                assert_eq!(sa.rows.len(), sb.rows.len());
                for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
                    assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
                }
            }
            assert!(oa.attr("star").unwrap().contains(if cowling { "Cowling" } else { "Z4c" }));
            // 3D output (t = 0, 0.75, 1.5): the same files after a stop and resume; ρ at the centre as observed
            for f in ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"] {
                assert_eq!(std::fs::read(a.join(f)).unwrap(), std::fs::read(b.join(f)).unwrap(), "{f}");
            }
            let h5 = hdf5_pure::File::open(a.join("star_fields/000002.h5")).unwrap();
            let rho = h5.dataset("level1_box1/rho").unwrap().read_f64().unwrap();
            assert_eq!(h5.dataset("level1_box1/vel").unwrap().shape().unwrap(), [41, 41, 41, 3]);
            assert_eq!(rho[(20 * 41 + 20) * 41 + 20], fa.rows.last().unwrap()[1]);
        }
        // a star on refined levels runs the cell-centred fluid on every box (roadmap 5f: refined_fluid's tests)
        assert!(refined_fluid_run(&crate::run::runfile::parse(&text.replace("points = 41", "points = 41\nlevels = 2")).unwrap()));
        // a pressure perturbation: near 1 only
        assert!(crate::run::runfile::parse(&text.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\npressure_factor = 2.0")).unwrap_err().contains("pressure_factor"));
        let rf = crate::run::runfile::parse(&text.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\npressure_factor = 0.99")).unwrap();
        assert!(matches!(rf.initial_data, InitialDataSpec::Tov { pressure_factor, .. } if pressure_factor == 0.99));
        std::fs::remove_dir_all(&base).ok();
    }

    /// Bowen–York data on refined boxes do not depend on the boxes' sizes: every box is solved with boundary
    /// values from its parent (before 0.6 each box used the far-field expansion of its own source, and the
    /// data near a moving black hole changed with the box size, enough to change the merger time).
    #[test]
    fn bowen_york_data_do_not_depend_on_the_box_size() {
        let text = |chain_points: usize| {
            format!(
                r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.5
points = 41
levels = 4
[grid.chains]
first_level = 3
points = {chain_points}
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.483
position = [1.53, 0.03, 0.03]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
bare_mass = 0.483
position = [-1.53, 0.03, 0.03]
momentum = [0.0, -0.133, 0.0]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
"#
            )
        };
        // χ on the finest level around puncture 1, by global coordinates
        let sample = |chain_points: usize| -> Vec<([i64; 3], f64)> {
            let rf = crate::run::runfile::parse(&text(chain_points)).unwrap();
            let t = build(&rf).unwrap();
            let l = t.levels.len() - 1;
            let b = t.levels[l].iter().position(|n| n.contains([1.53, 0.03, 0.03])).unwrap();
            let node = &t.levels[l][b];
            let (n, h) = (node.grid.n(), node.grid.h());
            let c = (n - 1) / 2;
            let mut out = Vec::new();
            for i in c - 4..=c + 4 {
                for j in c - 4..=c + 4 {
                    for k in c - 4..=c + 4 {
                        let x = [node.origin[0] + crate::spacetime::boundary::coord(i, n, h), node.origin[1] + crate::spacetime::boundary::coord(j, n, h), node.origin[2] + crate::spacetime::boundary::coord(k, n, h)];
                        out.push((x.map(|v| (v / h).round() as i64), node.grid.get(i, j, k, 0)));
                    }
                }
            }
            out
        };
        let (small, large) = (sample(17), sample(33));
        let mut worst = 0.0f64;
        for (key, v) in &small {
            let w = large.iter().find(|(k2, _)| k2 == key).expect("the same grid points").1;
            worst = worst.max((v - w).abs());
        }
        println!("Bowen–York χ near a puncture, boxes of 17 and 33 points: max difference {worst:.2e}");
        assert!(worst < 2e-4, "the data depend on the box size: {worst:.2e}");
    }

    /// `[grid] common_points`: the last single box above the chains (the common region) has its own size, the
    /// coarser single boxes `points`; `check` counts it; refused without chains from ≥ 2 and when not ≡ 1 (mod 4).
    #[test]
    fn a_common_region_of_its_own_size() {
        let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 2.0\npoints = 25\nlevels = 4\n[grid.chains]\nfirst_level = 4\npoints = 13\ncommon_points = 33\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [-3.0, 0.0, 0.0]\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [3.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
        let rf = crate::run::runfile::parse(text).unwrap();
        let r = layout(&rf).unwrap();
        assert_eq!(r.levels.iter().map(|l| l.iter().map(|nd| nd.grid.n()).collect::<Vec<_>>()).collect::<Vec<_>>(), [vec![25], vec![25], vec![33], vec![13, 13]]);
        assert_eq!((rf.grid.points_of_level(1), rf.grid.points_of_level(2)), (25, 33));
        let d = describe(&rf);
        assert!(d.contains("level 3 (the common region) 33³, half-width 8.000") && d.contains(&format!("{:.3} M points", (2 * 25usize.pow(3) + 33usize.pow(3) + 2 * 13usize.pow(3)) as f64 / 1e6)), "{d}");
        assert!(crate::run::runfile::parse(&text.replace("common_points = 33", "common_points = 31")).unwrap_err().contains("of the form 4k + 1"));
        assert!(crate::run::runfile::parse(&text.replace("first_level = 4", "first_level = 2")).unwrap_err().contains("common_points"));
    }

    /// A run file with one chain of boxes per puncture (`[grid.chains]`): the layout as asked, the punctures
    /// tracked through their boxes, and a stop and resume (the box layout and the
    /// common-horizon search state included) computationally equivalent to the straight run.
    #[test]
    fn chains_of_boxes_from_a_run_file() {
        let text = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.8
points = 29
levels = 3
[grid.chains]
first_level = 3
points = 17
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [-1.95, 0.05, 0.05]
[[initial_data.puncture]]
bare_mass = 0.5
position = [1.95, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.8
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 6.0
[[observe]]
kind = "horizon"
body = "common"
every = 0.2
level = 1
l_max = 4
max_separation = 5.0
r0 = 1.0
"#;
        let rf = crate::run::runfile::parse(text).unwrap();
        let t = build(&rf).unwrap();
        assert_eq!(t.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 1, 2]);
        assert!(describe(&rf).contains("one box of 17³ per puncture"));
        let base = std::env::temp_dir().join(format!("nr_chains_{}", std::process::id()));
        let (a, b) = (base.join("straight"), base.join("resumed"));
        run(&rf, "bbh", &a, &[], |_| {}).unwrap();
        run_with(&rf, "bbh", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
        run(&rf, "bbh", &b, &[], |_| {}).unwrap();
        let (oa, ob) = (RunOutput::read(&a.join("bbh.h5")).unwrap(), RunOutput::read(&b.join("bbh.h5")).unwrap());
        // the punctures move toward each other (the gauge); the boxes stay as laid out over this short run
        let tr = oa.series("track").unwrap();
        assert!(tr.rows.last().unwrap()[1] > -1.95 && tr.rows.last().unwrap()[4] < 1.95);
        // no common horizon this far apart: the search at t = 0 fails, and the next waits for the punctures to
        // come 10% closer (CommonSearch), also across the resume
        assert!(oa.series("horizon").unwrap().rows.iter().all(|r| r[1].is_nan()));
        for name in ["track", "constraints", "horizon"] {
            let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
            assert_eq!(sa.rows.len(), sb.rows.len());
            for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
                assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
            }
        }
        // chains and follow exclude each other; chains need punctures
        assert!(crate::run::runfile::parse(&text.replace("[initial_data]", "[grid.follow]\nbody = 1\n[initial_data]")).unwrap_err().contains("[grid.follow]"));
        std::fs::remove_dir_all(&base).ok();
    }

    /// After a failed common-horizon search the next waits for the punctures to come closer; once a horizon has
    /// been found, every output searches.
    #[test]
    fn common_horizon_search_after_a_failure() {
        let s = CommonSearch::Open;
        assert!(s.due(2.9));
        let s = s.after(false, 2.9, 0.9);
        assert_eq!(s, CommonSearch::Below(2.9 * 0.9));
        assert!(!s.due(2.7) && s.due(2.6));
        let s = s.after(true, 1.2, 0.9);
        assert_eq!(s, CommonSearch::Found);
        assert_eq!(s.after(false, 0.1, 0.9), CommonSearch::Found);
        assert!(s.due(0.1));
    }

    /// A binary with adaptive refinement (3d): the lapse criterion alone puts one box around each black hole on the
    /// finest level; the run regrids every two steps, and stopping after a regrid and resuming gives the straight
    /// run's output, computationally equivalent. With the punctures' tags (7f) and no criterion the boxes of
    /// `[grid.chains]` come back.
    #[test]
    fn adaptive_binary_from_a_run_file() {
        let text = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.8
points = 29
levels = 3
[grid.adaptive]
every_steps = 2
criterion = "lapse_gradient"
threshold = 0.05
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [-2.95, 0.05, 0.05]
[[initial_data.puncture]]
bare_mass = 0.5
position = [2.95, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 1.6
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 6.0
"#;
        let rf = crate::run::runfile::parse(text).unwrap();
        assert!(describe(&rf).contains("adaptive: levels 2.. rebuilt every 2 coarse steps"));
        let t = build(&rf).unwrap();
        let fine = t.levels.len() - 1;
        assert_eq!(t.levels[fine].len(), 2, "{:?}", t.levels.iter().map(|l| l.len()).collect::<Vec<_>>());
        for p in [[-2.95, 0.05, 0.05], [2.95, 0.05, 0.05]] {
            assert_eq!(t.levels[fine].iter().filter(|nd| nd.contains(p)).count(), 1);
        }
        let base = std::env::temp_dir().join(format!("nr_adaptive_{}", std::process::id()));
        let (a, b) = (base.join("straight"), base.join("resumed"));
        let mut regrids = 0;
        run(&rf, "bbh", &a, &[], |m| regrids += m.contains("regridded") as usize).unwrap();
        run_with(&rf, "bbh", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(5), ..Default::default() }, |_| {}).unwrap();
        run(&rf, "bbh", &b, &[], |_| {}).unwrap();
        let (oa, ob) = (RunOutput::read(&a.join("bbh.h5")).unwrap(), RunOutput::read(&b.join("bbh.h5")).unwrap());
        for name in ["track", "constraints"] {
            let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
            assert_eq!(sa.rows.len(), sb.rows.len());
            for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
                assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
            }
        }
        assert!(oa.series("constraints").unwrap().rows.iter().all(|r| r[1].is_finite()));
        assert!(regrids >= 2, "{regrids} regrids changed the layout");
        println!("adaptive binary: {regrids} regrids changed the layout; initial finest half-widths {:?}", t.levels[fine].iter().map(|nd| nd.half_width()).collect::<Vec<_>>());
        // (stopped after step 5, i.e. after the regrids at steps 2 and 4)
        // the punctures' tags alone reproduce the chains' boxes (9 points, centred within a parent cell)
        let chains = crate::run::runfile::parse(&text.replace("criterion = \"lapse_gradient\"\nthreshold = 0.05", "criterion = \"none\"\nbuffer = 0\n[grid.chains]\nfirst_level = 3\npoints = 9")).unwrap();
        let t = build(&chains).unwrap();
        assert_eq!(t.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 1, 2]);
        for (nd, p) in t.levels[2].iter().zip([[-2.95, 0.05, 0.05], [2.95, 0.05, 0.05]]) {
            assert_eq!(nd.grid.n(), 9);
            assert!((0..3).all(|k| (nd.origin[k] - p[k]).abs() <= 0.4 + 1e-9), "{:?} vs {p:?}", nd.origin);
        }
        // the keys check
        assert!(crate::run::runfile::parse(&text.replace("[initial_data]", "[grid.follow]\nbody = 1\n[initial_data]")).unwrap_err().contains("[grid.follow]"));
        assert!(crate::run::runfile::parse(&text.replace("lapse_gradient", "curl")).unwrap_err().contains("criterion"));
        std::fs::remove_dir_all(&base).ok();
    }

    /// Stop halfway with a checkpoint, resume: the output is computationally equivalent to the straight run's,
    /// and the checkpoint is removed at the end. A checkpoint of another run file is refused.
    #[test]
    fn stop_and_resume_equals_a_straight_run() {
        let text = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
levels = 2
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 0.8
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 0.2
level = 2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "track"
every = 0.1
[[observe]]
kind = "psi4"
every = 0.2
radius = 2.4
"#;
        let rf = crate::run::runfile::parse(text).unwrap();
        let base = std::env::temp_dir().join(format!("nr_resume_{}", std::process::id()));
        let (a, b) = (base.join("straight"), base.join("resumed"));
        run(&rf, "bh", &a, &[], |_| {}).unwrap();
        run_with(&rf, "bh", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(4), ..Default::default() }, |_| {}).unwrap();
        assert!(b.join("checkpoints/bh.ckpt").exists());
        // another run file must not resume from it
        let other = crate::run::runfile::parse(&text.replace("t_end = 0.8", "t_end = 1.2")).unwrap();
        assert!(run(&other, "bh", &b, &[], |_| {}).unwrap_err().contains("a checkpoint of another run: [evolution] t_end was 0.8 and is 1.2"));
        run(&rf, "bh", &b, &[], |_| {}).unwrap();
        let (oa, ob) = (RunOutput::read(&a.join("bh.h5")).unwrap(), RunOutput::read(&b.join("bh.h5")).unwrap());
        for name in ["constraints", "track", "psi4"] {
            let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
            assert_eq!(sa.rows.len(), sb.rows.len(), "{name}");
            for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
                assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
            }
        }
        assert!(!b.join("checkpoints/bh.ckpt").exists());
        std::fs::remove_dir_all(&base).ok();
    }

    /// BSSN from a run file (`[evolution] formulation = "bssn"`): the scheme is read, κ₁ = κ₂ = 0 and a κ key is
    /// refused; on a binary with chains of boxes Θ stays exactly 0 on every box (BSSN does not evolve it) while the
    /// other fields move away from the Z4c evolution of the same data.
    #[test]
    fn bssn_from_a_run_file() {
        let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 29\nlevels = 3\n[grid.chains]\nfirst_level = 3\npoints = 17\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [-1.95, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [1.95, 0.05, 0.05]\nmomentum = [0.0, -0.1, 0.0]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\nformulation = \"bssn\"\n";
        let rf = crate::run::runfile::parse(text).unwrap();
        let p = rf.gauge.params;
        assert!(p.formulation == crate::spacetime::z4c::Formulation::Bssn && p.damping == crate::spacetime::z4c::Damping::NONE && p.gauge.shift.eta() == Some(2.0));
        for k in ["kappa1 = 0.02", "kappa2 = 0.0"] {
            let e = crate::run::runfile::parse(&format!("{text}[evolution.damping]\n{k}\n")).unwrap_err();
            assert!(e.contains("no constraint damping"), "{e}");
        }
        assert!(crate::run::runfile::parse(&text.replace("\"bssn\"", "\"bsn\"")).unwrap_err().contains("[evolution] formulation = \"bsn\": use \"z4c\""));
        let z4c = crate::run::runfile::parse(&text.replace("formulation = \"bssn\"\n", "[evolution.damping]\nkappa1 = 0.02\n")).unwrap();
        let (mut tb, mut tz) = (build(&rf).unwrap(), build(&z4c).unwrap());
        let dt = rf.evolution.courant * rf.grid.spacing;
        for _ in 0..4 {
            tb.step(dt, &rf.gauge.params, rf.evolution.dissipation);
            tz.step(dt, &z4c.gauge.params, z4c.evolution.dissipation);
        }
        let (mut theta_b, mut theta_z, mut at_diff) = (0.0f64, 0.0f64, 0.0f64);
        for (lb, lz) in tb.levels.iter().zip(&tz.levels) {
            for (nb, nz) in lb.iter().zip(lz) {
                let (rb, rz) = (nb.grid.raw(), nz.grid.raw());
                for (pb, pz) in rb.chunks(crate::spacetime::z4c::Z4C_FIELDS).zip(rz.chunks(crate::spacetime::z4c::Z4C_FIELDS)) {
                    theta_b = theta_b.max(pb[crate::spacetime::z4c::Z_THETA].abs());
                    theta_z = theta_z.max(pz[crate::spacetime::z4c::Z_THETA].abs());
                    at_diff = at_diff.max((pb[crate::spacetime::z4c::Z_AT] - pz[crate::spacetime::z4c::Z_AT]).abs());
                }
            }
        }
        println!("after 4 coarse steps: max |Θ| BSSN {theta_b:e}, Z4c {theta_z:.2e}; max |ΔÃ_xx| {at_diff:.2e}");
        assert_eq!(theta_b, 0.0, "BSSN must keep Θ = 0");
        assert!(theta_z > 1e-8 && at_diff > 1e-8, "the schemes should differ");
    }

    /// The run file of the ignored test `a_single_puncture_with_bssn` (parsed by a quick test, so that it cannot rot unseen).
    const BSSN_PUNCTURE_RUN: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 1.6
points = 25
levels = 5
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 60.0
formulation = "bssn"
[[observe]]
kind = "constraints"
every = 5.0
level = 3
r_in = 2.0
r_out = 4.0
[[observe]]
kind = "horizon"
every = 10.0
body = 1
level = 3
r0 = 0.9
"#;

    /// A single black hole (m = 1) with BSSN and the moving-puncture gauge to t = 60 M on five levels (finest M/10), as
    /// the B-form test of roadmap 2g-b ran Z4c: it settles to the trumpet with M_irr ≈ 1 (1.0017 at t = 60). Without
    /// Θ and damping the constraints in the shell are higher than with Z4c and creep up slowly (H_rms 4.0e-3 at
    /// t = 20, 7.6e-3 at t = 60, 9.0e-3 at t = 75, about linearly; Z4c with κ₁ = 0.02: 7.7e-4 at t = 60), without
    /// exponential growth (run 14 Dec 2026).
    #[test]
    #[ignore = "about 15 minutes with 6 threads; run with --ignored"]
    fn a_single_puncture_with_bssn() {
        let text = BSSN_PUNCTURE_RUN;
        let dir = std::env::temp_dir().join(format!("nr_bssn_bh_{}", std::process::id()));
        run(&crate::run::runfile::parse(text).unwrap(), "bh", &dir, &[], |_| {}).unwrap();
        let o = RunOutput::read(&dir.join("bh.h5")).unwrap();
        let c = o.series("constraints").unwrap().rows.clone();
        let h = o.series("horizon").unwrap().rows.clone();
        for r in &h {
            println!("t = {:5.1}  M_irr = {:.5}  mean radius {:.4}", r[0], r[1], r[2]);
        }
        for r in &c {
            println!("t = {:5.1}  H_rms = {:.3e}  M_rms = {:.3e}", r[0], r[1], r[2]);
        }
        let m_end = h.last().unwrap()[1];
        assert!((m_end - 1.0).abs() < 0.01, "M_irr at the end {m_end}");
        let h_at = |t: f64| c.iter().find(|r| (r[0] - t).abs() < 1e-9).unwrap()[1];
        assert!(h_at(60.0) < 2.5 * h_at(20.0) && h_at(60.0) < 2e-2, "the constraints grow: {} → {}", h_at(20.0), h_at(60.0));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn refuses_a_horizon_search_that_does_not_fit() {
        let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.05, 0.05, 0.05]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\nbody = 1\nr0 = 0.7\n";
        let err = validate(&crate::run::runfile::parse(text).unwrap()).unwrap_err();
        assert!(err.contains("lower r0"), "{err}");
        assert!(validate(&crate::run::runfile::parse(&text.replace("r0 = 0.7", "r0 = 0.55")).unwrap()).is_ok());
    }

    #[test]
    fn refuses_a_puncture_on_a_grid_point() {
        let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
        let err = build(&crate::run::runfile::parse(text).unwrap()).err().unwrap();
        assert!(err.contains("lies on a grid point"), "{err}");
    }

    /// `solver = "spectral"`: Bowen–York data solved once and evaluated on every level agree with the
    /// finite-difference solve on each box to that solver's error, and stay finite everywhere.
    #[test]
    fn spectral_puncture_data_on_every_level() {
        let text = |solver: &str| {
            format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n{solver}\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [1.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [-0.95, 0.05, 0.05]\nmomentum = [0.0, -0.1, 0.0]\nspin = [0.0, 0.0, 0.05]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n")
        };
        let fd = build(&crate::run::runfile::parse(&text("")).unwrap()).unwrap();
        let sp = build(&crate::run::runfile::parse(&text("solver = \"spectral\"\nn_a = 24\nn_b = 24\nn_phi = 8")).unwrap()).unwrap();
        let st = fd.levels[0][0].grid.raw().len() / 25usize.pow(3);
        for (l, (a, b)) in fd.levels.iter().zip(&sp.levels).enumerate() {
            let (ra, rb) = (a[0].grid.raw(), b[0].grid.raw());
            assert!(rb.iter().all(|v| v.is_finite()));
            let d = ra.chunks(st).zip(rb.chunks(st)).map(|(x, y)| (x[crate::spacetime::z4c::Z_CHI] - y[crate::spacetime::z4c::Z_CHI]).abs()).fold(0.0, f64::max);
            println!("level {l}: max |χ_FD − χ_spectral| = {d:.2e}");
            assert!(d > 0.0 && d < 5e-3, "level {l}: {d:e}");
        }
    }

    /// `kind = "xcts"` with black holes on refined levels: with K = 0 and no matter the conformal factor is
    /// the Bowen–York puncture solution, so χ and the extrinsic curvature on every level equal those of
    /// `kind = "punctures"` with the same finite differences up to the far-field boundary sums of the coarsest level (the XCTS solve sums the
    /// sources' moments over the unknowns only); the lapse is the XCTS one (positive, below one), the shift
    /// Ω × r; with `[gauge] initial` the gauge is the usual one. `roemer check` describes the data.
    #[test]
    fn xcts_black_holes_on_every_level() {
        use crate::spacetime::z4c::{Z_ALPHA, Z_AT, Z_BETA, Z_CHI};
        let text = |kind: &str, extra: &str, gauge: &str| format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"{kind}\"\n{extra}\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [1.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [-0.95, 0.05, 0.05]\nmomentum = [0.0, -0.1, 0.0]\nspin = [0.0, 0.0, 0.05]\n[gauge]\neta = 2.0\n{gauge}[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n");
        let rf = crate::run::runfile::parse(&text("xcts", "omega = [0.0, 0.0, 0.02]", "")).unwrap();
        assert!(describe(&rf).contains("extended conformal thin sandwich") && describe(&rf).contains("2 black hole(s)"), "{}", describe(&rf));
        assert_eq!(rf.initial_data.puncture_positions().len(), 2);
        let xc = build(&rf).unwrap();
        let by = build(&crate::run::runfile::parse(&text("punctures", "solver = \"finite_difference\"", "")).unwrap()).unwrap();
        let st = xc.levels[0][0].grid.raw().len() / 25usize.pow(3);
        for (l, (a, b)) in xc.levels.iter().zip(&by.levels).enumerate() {
            let (ra, rb) = (a[0].grid.raw(), b[0].grid.raw());
            assert!(ra.iter().all(|v| v.is_finite()));
            let dchi = ra.chunks(st).zip(rb.chunks(st)).map(|(x, y)| (x[Z_CHI] - y[Z_CHI]).abs()).fold(0.0, f64::max);
            let dat = ra.chunks(st).zip(rb.chunks(st)).map(|(x, y)| (0..6).map(|c| (x[Z_AT + c] - y[Z_AT + c]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
            let (amin, amax) = ra.chunks(st).fold((f64::MAX, f64::MIN), |(lo, hi), x| (lo.min(x[Z_ALPHA]), hi.max(x[Z_ALPHA])));
            let n = a[0].grid.n();
            let dshift = ra
                .chunks(st)
                .enumerate()
                .map(|(p, x)| {
                    let h = a[0].grid.h();
                    let (gx, gy) = (a[0].origin[0] + crate::spacetime::boundary::coord(p / (n * n), n, h), a[0].origin[1] + crate::spacetime::boundary::coord((p / n) % n, n, h));
                    (x[Z_BETA] + 0.02 * gy).abs().max((x[Z_BETA + 1] - 0.02 * gx).abs()).max(x[Z_BETA + 2].abs())
                })
                .fold(0.0, f64::max);
            println!("XCTS level {l}: |χ − χ_BY| {dchi:.1e}, |Ã − Ã_BY| {dat:.1e}, α in [{amin:.3}, {amax:.3}], |β − Ω×r| {dshift:.1e}");
            assert!(dchi < 2e-4 && dat < 1e-4, "level {l}: {dchi:e} {dat:e}");
            assert!(amin > 0.0 && amax < 1.0 && dshift < 1e-12, "level {l}: α {amin} … {amax}, shift {dshift:e}");
        }
        // the standard gauge: pre-collapsed lapse, zero shift
        let std = build(&crate::run::runfile::parse(&text("xcts", "", "initial = \"pre_collapsed\"\n")).unwrap()).unwrap();
        let r = std.levels[1][0].grid.raw();
        assert!(r.chunks(st).all(|x| (x[Z_ALPHA] - x[Z_CHI].sqrt()).abs() < 1e-14 && x[Z_BETA..Z_BETA + 3].iter().all(|b| *b == 0.0)));
        // errors
        let bad = |from: &str, to: &str| crate::run::runfile::parse(&text("xcts", "", "").replacen(from, to, 1)).unwrap_err();
        assert!(bad("kind = \"xcts\"", "kind = \"xcts\"\nlapse_at_puncture = 2.0").contains("lapse_at_puncture"));
        assert!(bad("eta = 2.0", "eta = 2.0\ninitial = \"zero\"").contains("[gauge] initial"));
        assert!(bad("[gauge]", "[[initial_data.star]]\nrho_c = 1e-3\n[gauge]").contains("system = \"fluid\""));
        assert!(bad("bare_mass = 0.5", "bare_mass = 0.0").contains("[[initial_data.puncture 1]] bare_mass"));
        assert!(crate::run::runfile::parse(&text("xcts", "", "").replace("[[initial_data.puncture]]", "[[initial_data.hole]]")).unwrap_err().contains("unknown key 'hole'"));
    }

    /// `kind = "xcts"` with a star: the spacetime solved with the TOV star as matter equals the TOV solution
    /// to truncation error, and the star evolves like the `tov` one.
    #[test]
    fn a_star_from_xcts() {
        let xcts = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\nr_out = 6.0\n";
        let tov = xcts.replace("kind = \"xcts\"\n[[initial_data.star]]", "kind = \"tov\"");
        let (rx, rt) = (crate::run::runfile::parse(xcts).unwrap(), crate::run::runfile::parse(&tov).unwrap());
        assert!(rx.initial_data.is_star() && describe(&rx).contains("TOV star"));
        let (bx, bt) = (build(&rx).unwrap(), build(&rt).unwrap());
        let st = bx.levels[0][0].grid.raw().len() / 41usize.pow(3);
        let (ax, at) = (bx.levels[0][0].grid.raw(), bt.levels[0][0].grid.raw());
        let d = |f: usize| ax.chunks(st).zip(at.chunks(st)).map(|(x, y)| (x[f] - y[f]).abs()).fold(0.0, f64::max);
        let (dchi, dalpha) = (d(crate::spacetime::z4c::Z_CHI), d(crate::spacetime::z4c::Z_ALPHA));
        println!("XCTS star against TOV (h = 0.5): |χ| {dchi:.1e}, |α| {dalpha:.1e}");
        assert!(dchi < 1e-4 && dalpha < 1e-4, "{dchi:e} {dalpha:e}");
        let base = std::env::temp_dir().join(format!("nr_xcts_star_{}", std::process::id()));
        run(&rx, "star", &base, &[], |_| {}).unwrap();
        let o = RunOutput::read(&base.join("star.h5")).unwrap();
        let f = o.series("fluid").unwrap();
        let (rho0, rho1) = (f.rows[0][1], f.rows.last().unwrap()[1]);
        assert!((rho1 / rho0 - 1.0).abs() < 0.01, "central density {rho0} -> {rho1}");
        assert!(o.attr("star").unwrap().contains("XCTS"));
        std::fs::remove_dir_all(&base).ok();
        // cowling is allowed with a star, refinement is not
        assert!(crate::run::runfile::parse(&xcts.replace("t_end = 1.0", "t_end = 1.0\ncowling = true").replace("eta = 2.0\n", "").replace("[evolution.damping]\nkappa1 = 0.02\n", "")).is_ok());
        assert!(crate::run::runfile::parse(&xcts.replace("points = 41", "points = 41\nlevels = 2")).unwrap_err().contains("one level"));
    }
}
