//! Running a format-2 run file ([`crate::runfile`]) on the CPU, with output to one HDF5 file
//! ([`crate::output`]).
//!
//! The levels are nested boxes centred on `[grid] centre` (one level is a plain grid). Observers:
//!
//! | kind | keys (defaults) | columns |
//! |---|---|---|
//! | `constraints` | `level` (finest), `r_in` (0), `r_out` (0.8 × the level's half-width), `centre` (grid centre) | t, H_rms, M_rms |
//! | `adm` | `radius` (0.8 × the coarsest half-width), `n_theta` (16) | t, M_ADM, J_z |
//! | `horizon` | `puncture` (1-based) or `centre`, `level` (finest), `r0` (1.0), `l_max` (6); without `puncture`: the common horizon, searched once the punctures are within `max_separation` (3 total masses), and after a failed search only once their separation is below `retry_shrink` (0.9) times that of the failed search | t, M_irr, mean_radius, residual, J_x, J_y, J_z, M_H, chi, J_akv, lambda_akv, M_2, M_3, M_4, J_2, J_3, J_4 |
//! | `track` | — | t, then x_i, y_i, z_i per puncture |
//! | `psi4` | `radius` (0.8 × the coarsest half-width), `n_theta` (12) | t, abs_psi4_20, abs_psi4_22, E_rad |
//! | `waves` | `radii` ([0.8 × the coarsest half-width]), `l_max` (4), `n_theta` (2 l_max + 4) | t, then per radius r and mode (l, m): `r<r>_l<l>m<m>_re`, `_im` (Ψ₄ modes, [`crate::waveforms`], each sphere on the finest level that holds it) |
//! | `fields` | `fields` (alpha, chi, K, H; + rho for stars), `levels` ("all"), `stride` (1), `precision` ("double"), `plane` (none: the volume; "xy", "xz" or "yz"), `plane_at` (the grid centre) | 3D data for ParaView/VisIt: `<name>_<series>.xmf` and one HDF5 file per output ([`crate::fields_output`]); in `<name>.h5` the series t, blocks and `<series>_blocks` |
//!
//! Every column of every observer is a dataset in the output file. Checkpoints make runs resumable
//! ([`RunOptions`]). On the GPU with `[evolution] device = "gpu"` through a program that supplies
//! the steppers (roemer), bit for bit.

use crate::horizon::{find_horizon, HorizonSettings};
use crate::output::RunOutput;
use crate::punctures::{brill_lindquist, psi, BowenYork, BowenYorkData, InitialLapse, Puncture};
use crate::refinement_tree::{FollowTarget, PunctureTags, RefinedTree, RefinementTagger};
use crate::runfile::{InitialDataSpec, ObserveSpec, RunFile};
use crate::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::path::Path;

mod refined_fluid;

/// An observer's number key, `d` when not given (its type checked when the run file was read,
/// [`crate::runfile::check_observer`]).
fn key_f64(o: &ObserveSpec, k: &str, d: f64) -> f64 {
    o.number(k).unwrap_or(d)
}
/// An observer's whole-number key, `d` when not given (checked as [`key_f64`]).
fn key_usize(o: &ObserveSpec, k: &str, d: usize) -> usize {
    o.integer(k).unwrap_or(d)
}

/// A run's checkpoint identity, and the identities of earlier releases' checkpoints of the same run that are
/// accepted when resuming: the run file's `Debug` form with `[evolution] device` set to "cpu" (the processor and the
/// GPU give the same results bit for bit, so a checkpoint written on one resumes on the other), and the form with
/// "gpu" that runs on the GPU wrote before 0.9. The first is written.
///
/// Written by the frozen printers of [`crate::checkpoint::identity_v1`] (0.10 step 1): the same strings as the run
/// file's `Debug` form at 0.9, whatever later becomes of the types' `Debug`.
pub fn checkpoint_identities(rf: &RunFile) -> [String; 2] {
    crate::checkpoint::identity_v1::forms(rf)
}

/// Whether a checkpoint's identity `saved` is one of this run's ([`checkpoint_identities`]).
fn same_run(saved: &[u8], identities: &[String; 2]) -> bool {
    identities.iter().any(|i| i.as_bytes() == saved)
}

/// Write the checkpoint `bytes` to `path` atomically (through `.ckpt.tmp`), the one before kept as `.ckpt.prev`.
fn write_checkpoint(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let tmp = path.with_extension("ckpt.tmp");
    std::fs::write(&tmp, bytes).map_err(|e| format!("{}: {e}", tmp.display()))?;
    if path.exists() {
        std::fs::rename(path, path.with_extension("ckpt.prev")).map_err(|e| format!("{}: {e}", path.display()))?;
    }
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

/// Remove a finished run's checkpoint and the one kept before it.
fn remove_checkpoints(path: &Path) {
    for p in [path.to_path_buf(), path.with_extension("ckpt.prev")] {
        let _ = std::fs::remove_file(p);
    }
}

/// The output attribute that lists the programs that resumed a run: the output (and its `version` and
/// `git_commit`) comes from the checkpoint, i.e. from the program that started the run.
pub const RESUMED_BY: &str = "resumed_by";

/// On a resume: append the resuming program's `version` and `git_commit` (from `attrs`, as `roemer` passes them),
/// the time (UTC) and the run's time `t` to the output's [`RESUMED_BY`] ("; " between resumes).
fn note_resume(out: &mut RunOutput, attrs: &[(&str, &str)], t: f64) {
    let get = |k: &str| attrs.iter().find(|(a, _)| *a == k).map_or("unknown", |(_, v)| *v);
    let entry = format!("version {} (git {}) at {} from t = {t}", get("version"), get("git_commit"), utc_now());
    let all = match out.attr(RESUMED_BY) {
        Some(v) if !v.is_empty() => format!("{v}; {entry}"),
        _ => entry,
    };
    out.set_attr(RESUMED_BY, &all);
}

/// The time now as "YYYY-MM-DD hh:mm:ss UTC" (civil date from the days since 1970, H. Hinnant's algorithm).
fn utc_now() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs()) as i64;
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC", rem / 3600, rem % 3600 / 60, rem % 60)
}

/// Half-width of the first box of level `l`.
fn half_width(r: &RefinedTree, l: usize) -> f64 {
    r.levels[l][0].half_width()
}

/// The extraction radii of a `waves` observer: `radii`, else 0.8 × the coarsest half-width.
fn wave_radii(o: &ObserveSpec, r: &RefinedTree) -> Vec<f64> {
    match o.keys.get("radii").and_then(|v| v.as_array()) {
        Some(a) => a.iter().map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).expect("radii: numbers, checked when the run file was read")).collect(),
        None => vec![0.8 * half_width(r, 0)],
    }
}

/// The columns of a `waves` observer: t, then the real and imaginary parts of Ψ₄'s modes (l, m) up to `l_max` at
/// each radius.
fn waves_columns(o: &ObserveSpec, r: &RefinedTree) -> Vec<String> {
    let mut c = vec!["t".to_string()];
    for rad in wave_radii(o, r) {
        for (l, m) in crate::waveforms::mode_list(key_usize(o, "l_max", 4) as i64) {
            c.push(format!("r{rad}_l{l}m{m}_re"));
            c.push(format!("r{rad}_l{l}m{m}_im"));
        }
    }
    c
}

/// A row of a `waves` observer at time `t`: each sphere on the finest level whose first box holds it (centred like
/// level 0, with the interpolation's margin). Ψ₄ is taken from the vacuum Weyl tensor: for stars the spheres lie
/// outside the matter (the atmosphere's contribution is negligible).
fn waves_row(o: &ObserveSpec, r: &RefinedTree, t: f64) -> Vec<f64> {
    let l_max = key_usize(o, "l_max", 4);
    let nt = key_usize(o, "n_theta", 2 * l_max + 4);
    let mut weyl: Vec<Option<Vec<f64>>> = vec![None; r.levels.len()];
    let mut row = vec![t];
    for rad in wave_radii(o, r) {
        let l = (0..r.levels.len()).rev().find(|&l| rad < half_width(r, l) - 3.0 * r.levels[l][0].grid.h() && r.levels[l][0].origin == r.levels[0][0].origin).unwrap_or(0);
        let c = &r.levels[l][0].grid;
        let w = weyl[l].get_or_insert_with(|| c.weyl_fields());
        let sphere = crate::sphere::SphereQuadrature::new(rad, nt);
        let psi4 = crate::psi4::sample_psi4(w, c.n(), c.h(), &sphere);
        for v in crate::waveforms::modes(&sphere, &psi4, l_max as i64) {
            row.extend(v);
        }
    }
    row
}

/// The box of level `l` that contains `x`, else the first.
fn box_at(r: &RefinedTree, l: usize, x: [f64; 3]) -> usize {
    r.levels[l].iter().position(|n| n.contains(x)).unwrap_or(0)
}

/// Whether `rf` runs the fluid on refinement boxes (roadmap 5f): `kind = "stars"`, or a star with `[grid] levels > 1`.
pub fn refined_fluid_run(rf: &RunFile) -> bool {
    matches!(rf.initial_data, InitialDataSpec::Stars { .. }) || (rf.initial_data.is_star() && rf.grid.levels > 1)
}

/// The checks of a refined fluid run's stars that need no data ([`refined_fluid::check_stars`]): for `roemer
/// lorene-points`, before the boxes' points are written.
pub(crate) fn check_refined_stars(rf: &RunFile) -> Result<(), String> {
    refined_fluid::check_stars(rf)
}

/// The boxes of a refined fluid run (`refined_fluid_run`) with the stars' spacetime and fluid on every box.
pub fn build_fluid_tree(rf: &RunFile) -> Result<crate::fluid_tree::FluidTree, String> {
    refined_fluid::check_stars(rf)?;
    refined_fluid::build_fluid_tree(rf)
}

/// The levels of `rf` with their initial data: one box per level centred on `[grid] centre`, or with
/// `chains_from`, single boxes down to that level and one box per puncture below.
pub fn build(rf: &RunFile) -> Result<RefinedTree, String> {
    build_with(rf, None)
}

/// [`build`], with the tags of `tagger` (users, matter models: roadmap 7f) for an adaptive run: the boxes are
/// regridded on the initial data (up to four passes, until the layout settles) and the data are then set up
/// again on the final boxes.
pub fn build_with(rf: &RunFile, tagger: Option<&dyn RefinementTagger>) -> Result<RefinedTree, String> {
    if refined_fluid_run(rf) {
        refined_fluid::check_stars(rf)?;
    }
    let mut r = layout(rf)?;
    fill_initial(rf, &mut r)?;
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
            fill_initial(rf, &mut r)?;
        }
    }
    Ok(r)
}

/// The punctures' initial positions (`kind = "punctures"` or `"xcts"` black holes; none for other data).
fn initial_punctures(rf: &RunFile) -> Vec<[f64; 3]> {
    rf.initial_data.puncture_positions()
}

/// One regrid of an adaptive run: the criterion, the punctures' tags (`puncture_points`) at `punctures`, and
/// `tagger`'s.
fn regrid_run(a: &crate::runfile::AdaptiveSpec, r: &mut RefinedTree, punctures: &[[f64; 3]], tagger: Option<&dyn RefinementTagger>) -> Result<crate::refinement_tree::RegridReport, String> {
    let pt = PunctureTags { positions: punctures.to_vec(), points: a.puncture_points };
    let mut all: Vec<&dyn RefinementTagger> = Vec::new();
    if a.puncture_points > 0 {
        all.push(&pt);
    }
    if let Some(t) = tagger {
        all.push(t);
    }
    let any = crate::refinement_tree::adaptive::AnyTagger(all);
    r.regrid(&a.settings, (!any.0.is_empty()).then_some(&any as &dyn RefinementTagger))
}

/// The boxes of `rf` (fields not set).
pub(crate) fn layout(rf: &RunFile) -> Result<RefinedTree, String> {
    let g = &rf.grid;
    let layout: Vec<Vec<(Z4cGrid, [f64; 3])>> = match g.chains_from {
        Some(c) => {
            // one chain per puncture, or per star
            let ps = rf.initial_data.follow_positions();
            if ps.is_empty() {
                return Err("[grid] chains_from needs punctures or stars".into());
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
    let mut r = RefinedTree::new(layout)?;
    if !g.periodic {
        r.levels[0][0].grid.set_radpower(Some(1.0));
    }
    Ok(r)
}

/// Set the initial data of `rf` on every box of `r`.
fn fill_initial(rf: &RunFile, r: &mut RefinedTree) -> Result<(), String> {
    let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
    match &rf.initial_data {
        InitialDataSpec::Flat => r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3])),
        InitialDataSpec::Punctures(ps, solver) => {
            punctures_off_grid(r, &rf.initial_data.puncture_positions(), None)?;
            let bowen_york = ps.iter().any(|p| p.momentum != [0.0; 3] || p.spin != [0.0; 3]);
            if !bowen_york {
                let bl: Vec<Puncture> = ps.iter().map(|p| Puncture { mass: p.mass, position: p.position }).collect();
                r.fill_from_adm(brill_lindquist(bl, lapse));
            } else if let crate::runfile::PunctureSolver::Spectral(res) = solver {
                // solved once on all of space, then evaluated on every box (global coordinates)
                let all: Vec<BowenYork> = ps.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect();
                let data = crate::two_punctures::TwoPunctures::solve(&all, *res)?;
                r.fill_from_adm(data.adm(lapse));
            } else {
                // the puncture equation, level by level: the coarsest box with the far-field boundary values, every
                // finer box with u on its boundary layers interpolated from its parent's solution (so the data do
                // not depend on the boxes' sizes), each in its own (local) coordinates
                let mut solved: Vec<Vec<BowenYorkData>> = Vec::new();
                let mut solved_origins: Vec<Vec<[f64; 3]>> = Vec::new();
                for l in 0..r.levels.len() {
                    let mut this_level = Vec::new();
                    for node in r.levels[l].iter_mut() {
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
                            return Err(format!("Bowen–York data on level {}: a box's boundary lies outside its parent", l + 1));
                        }
                        node.grid.fill_from_adm(data.adm(lapse));
                        this_level.push(data);
                    }
                    solved_origins.push(r.levels[l].iter().map(|nd| nd.origin).collect());
                    solved.push(this_level);
                }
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
                build_xcts_black_holes(r, spec, lapse)?;
            }
        }
        // the star's spacetime on its one level (the fluid itself is set up by the fluid branch of run_with)
        InitialDataSpec::Tov { k, gamma, rho_c, eos, .. } if r.levels.len() == 1 => {
            let tov = crate::fluid3d::Tov::solve_eos(&crate::runfile::star_eos(*gamma, eos), *k, *rho_c);
            r.levels[0][0].grid.fill_from_adm(|x| tov.at(x).0);
        }
        // stars on refined levels: every box (global coordinates)
        InitialDataSpec::Tov { k, gamma, rho_c, eos, .. } => {
            let tov = crate::fluid3d::Tov::solve_eos(&crate::runfile::star_eos(*gamma, eos), *k, *rho_c);
            r.fill_from_adm(|x| tov.at(x).0);
        }
        InitialDataSpec::Stars { gamma, stars, eos, .. } => {
            let eos = crate::runfile::star_eos(*gamma, eos);
            let ms: Vec<crate::fluid_tree::stars::MovingStar> =
                stars.iter().map(|s| crate::fluid_tree::stars::MovingStar { tov: crate::fluid3d::Tov::solve_eos(&eos, s.k, s.rho_c), position: s.position, velocity: s.velocity }).collect();
            r.fill_from_adm(|x| crate::fluid_tree::stars::superposed(&ms, x).0);
        }
        // imported data (roadmap 5g): the values at every point of every box (the fluid is set up by run_fluid)
        InitialDataSpec::Lorene(spec) => {
            let data = crate::lorene::LoreneData::read(std::path::Path::new(&spec.file))?;
            for node in r.levels.iter_mut().flatten() {
                fill_lorene(&mut node.grid, node.origin, &data, spec, lapse)?;
            }
        }
        InitialDataSpec::Other { kind, .. } => return Err(format!("initial data kind '{kind}' is provided by a study's crate, not by the package")),
    }
    let _ = psi;
    Ok(())
}

/// The spacetime of imported LORENE data on a box centred at `origin`, after checking that every point was
/// evaluated: the data set's lapse and shift, or the standard initial gauge (`lapse`, zero shift).
fn fill_lorene(grid: &mut Z4cGrid, origin: [f64; 3], data: &crate::lorene::LoreneData, spec: &crate::runfile::LoreneSpec, lapse: InitialLapse) -> Result<(), String> {
    let n = grid.n();
    let global = |x: [f64; 3]| [x[0] + origin[0], x[1] + origin[1], x[2] + origin[2]];
    data.check_covers((0..n * n * n).map(|p| global(grid.point(p / (n * n), (p / n) % n, p % n))))?;
    let adm = data.adm((!spec.gauge_from_data).then_some(lapse));
    grid.fill_from_adm(|x| adm(global(x)));
    Ok(())
}

/// With the initial lapse α = 1 ([`InitialLapse::One`]) a puncture closer than this many cells (of the finest box
/// holding it) to a grid point is refused: the huge values of ψ at that point blow the gauge up within the first
/// steps. Measured (16 Dec 2026, review 5.2) with a puncture of mass 1 on three levels of 33 points, finest h = 0.125,
/// moved from the point at the origin along (3, 2, 1): at 0.30 cells (the review's (0.03, 0.02, 0.01)) and 0.45 cells
/// the shift blew up by t = 0.375; at 0.5, 0.55, 0.6, 0.75 and 0.87 cells (half a cell along each axis) the run went
/// to t = 10. So the limit is the smallest distance that ran. The pre-collapsed lapse α = ψ⁻² has no such limit.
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
                    return Err(format!("puncture {} at {:?} lies on a grid point of level {l}: move it by half a cell", i + 1, p));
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
                    "puncture {} at {:?} lies {d:.2} cells from a grid point of level {} (h = {h}): with the initial lapse 1 a puncture this close to a point blows the gauge up; move it at least {NEAR_POINT_CELLS} cells away (half a cell along each axis is safest), or use [gauge] initial_lapse = \"pre-collapsed\"",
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
fn xcts_gauge(spec: &crate::runfile::XctsSpec, lapse: InitialLapse) -> Option<InitialLapse> {
    (!spec.solved_gauge).then_some(lapse)
}

fn xcts_options(spec: &crate::runfile::XctsSpec) -> crate::xcts::XctsOptions {
    crate::xcts::XctsOptions { tolerance: spec.tolerance, ..Default::default() }
}

/// The TOV solution of `kind = "xcts"` with a star.
fn xcts_star_tov(spec: &crate::runfile::XctsSpec) -> crate::fluid3d::Tov {
    let st = spec.star.as_ref().expect("a star");
    crate::fluid3d::Tov::solve_eos(&crate::runfile::star_eos(st.gamma, &st.eos), st.k, st.rho_c)
}

/// The XCTS solve for a star (its TOV profile as the matter source) on one grid with far-field boundary values.
fn solve_xcts_star(spec: &crate::runfile::XctsSpec, tov: &crate::fluid3d::Tov, n: usize, h: f64) -> Result<crate::xcts::XctsSolution, String> {
    let matter = crate::xcts::TovMatter(tov);
    let problem = crate::xcts::XctsProblem { matter: Some(&matter), omega: spec.omega, ..Default::default() };
    crate::xcts::solve(&problem, &crate::xcts::XctsGrid::new(n, h, [0.0; 3]), &xcts_options(spec))
}

/// XCTS black holes, level by level: the coarsest box with far-field boundary values, every finer box with
/// the regular parts on its boundary layers (and as its first guess) interpolated from its parent's solution,
/// as the Bowen–York solve does.
fn build_xcts_black_holes(r: &mut RefinedTree, spec: &crate::runfile::XctsSpec, lapse: InitialLapse) -> Result<(), String> {
    use crate::xcts::{solve, XctsGrid, XctsProblem, XctsSolution};
    let problem = XctsProblem {
        black_holes: spec.black_holes.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect(),
        lapse_at_puncture: spec.lapse_at_puncture,
        omega: spec.omega,
        ..Default::default()
    };
    let opts = xcts_options(spec);
    let mut parents: Vec<XctsSolution> = Vec::new();
    for l in 0..r.levels.len() {
        let mut this_level = Vec::new();
        for node in r.levels[l].iter_mut() {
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
            this_level.push(sol);
        }
        parents = this_level;
    }
    Ok(())
}

/// Checks that need the levels' geometry: every horizon search must start inside its level, with
/// the four cells of margin the finder's stencils need (the start is 1.3 × r0 about its centre).
pub fn validate(rf: &RunFile) -> Result<(), String> {
    let g = &rf.grid;
    // the observers' keys and their types (as when read; again here for run files built in code)
    for (i, o) in rf.observe.iter().enumerate() {
        crate::runfile::check_observer(o, &format!("observe {}", i + 1))?;
    }
    let punctures = rf.initial_data.puncture_positions();
    // extraction spheres must lie inside the coarsest level with the interpolation's margin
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
            return Err(format!("puncture {}: mass {m} must be positive", i + 1));
        }
        if off(g.centre) + r_h >= half0 {
            return Err(format!(
                "puncture {} (mass {m} at {p:?}): its horizon (radius about m/2 = {r_h:.3}) does not fit in the domain (half-width {half0:.3} about {:?}); make the domain larger or the mass smaller",
                i + 1,
                g.centre
            ));
        }
        // the finest level whose box holds the puncture (levels of chains: one box on each puncture); adaptive
        // levels are laid out at run time and not checked here
        let fixed = g.adaptive.as_ref().map_or(g.levels, |a| a.settings.from.max(1).min(g.levels));
        let finest = (0..fixed).rev().find_map(|l| {
            let h = g.spacing / (1u64 << l) as f64;
            let chain = g.chains_from.is_some_and(|c| l >= c);
            let half = (if chain { g.chain_points } else { g.points_of_level(l) } - 1) as f64 / 2.0 * h;
            (chain || off(g.centre) < half).then_some((l, half))
        });
        if let Some((l, half)) = finest
            && r_h > half
        {
            return Err(format!(
                "puncture {} (mass {m} at {p:?}): its horizon (radius about m/2 = {r_h:.3}) is larger than the finest box around it (level {}, half-width {half:.3}); use fewer levels or more points per box",
                i + 1,
                l + 1
            ));
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind == "waves" {
            if let Some(a) = o.keys.get("radii").and_then(|v| v.as_array()) {
                for v in a {
                    let rad = v.as_float().or(v.as_integer().map(|x| x as f64)).unwrap_or(-1.0);
                    if !(rad > 0.0 && rad < half0 - 3.0 * g.spacing) {
                        return Err(format!("[[observe {}]] waves: radius {rad} must lie inside the coarsest level (half-width {half0}) by three cells", i + 1));
                    }
                }
            }
        }
    }
    let star = rf.initial_data.is_star();
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind == "fields" {
            crate::fields_output::FieldsSpec::parse(o, g.levels, star).map_err(|e| format!("[[observe {}]] {e}", i + 1))?;
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind == "tracers" {
            if !star {
                return Err(format!("[[observe {}]] tracers ride on a fluid (initial_data kind = \"tov\", \"stars\" or \"xcts\" with a star)", i + 1));
            }
            crate::tracers::TracerSpec::parse(o).map_err(|e| format!("[[observe {}]] {e}", i + 1))?;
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
        let centre = match o.integer("puncture") {
            Some(k) if k >= 1 && k <= punctures.len() => punctures[k - 1],
            Some(k) => return Err(format!("[[observe {}]] puncture = {k}: there are {} punctures", i + 1, punctures.len())),
            // a common horizon on a level of chains is searched once the chains have merged
            None if chain => continue,
            None => g.centre,
        };
        // a chain's box is centred on its puncture to within half a parent cell
        let off = if chain { h } else { (0..3).map(|a| (centre[a] - g.centre[a]).abs()).fold(0.0, f64::max) };
        let reach = 1.3 * key_f64(o, "r0", 1.0) + off;
        if reach > half - 4.0 * h {
            return Err(format!(
                "[[observe {}]] horizon: the search starts at radius {:.3} about its centre, which needs a level of half-width ≥ {:.3}; level {} has {half:.3}: lower r0 or choose a coarser level",
                i + 1,
                1.3 * key_f64(o, "r0", 1.0),
                reach + 4.0 * h,
                l + 1
            ));
        }
    }
    Ok(())
}

/// The points of all boxes of `rf` as laid out at the start.
fn total_points(rf: &RunFile) -> usize {
    let g = &rf.grid;
    let n_punct = rf.initial_data.follow_positions().len();
    match g.chains_from {
        Some(c) => g.points.pow(3) * (c - 1) + g.common_points.pow(3) + g.chain_points.pow(3) * n_punct * (g.levels - c),
        None => g.points.pow(3) * g.levels,
    }
}

/// The processor memory a run of `rf` needs, in GB, as [`describe`] reports it: the spacetime (about nine copies
/// of its 22 fields per point) and, for stars on refined levels, the fluid on every cell. (Runs on the GPU keep the
/// state on the processor too.)
pub fn memory_estimate_gb(rf: &RunFile) -> f64 {
    let pts = total_points(rf) as f64;
    let fluid = if refined_fluid_run(rf) { pts * refined_fluid::FLUID_DOUBLES_PER_CELL * 8.0 / 1e9 } else { 0.0 };
    pts * 22.0 * 8.0 * 9.0 / 1e9 + fluid
}

/// What `roemer check` checks without setting up the initial data: [`validate`], the stars' places, the boxes'
/// layout (allocated, not filled: call it only when [`memory_estimate_gb`] fits the machine) and the punctures'
/// places relative to the grid points. [`build`] checks all of that and the initial data themselves.
pub fn check_layout(rf: &RunFile) -> Result<(), String> {
    validate(rf)?;
    if refined_fluid_run(rf) {
        refined_fluid::check_stars(rf)?;
    }
    punctures_placed(rf, &layout(rf)?)
}

/// The punctures' places on the boxes of `r` for a run of `rf` ([`punctures_off_grid`], with the near-point limit
/// where the initial lapse is 1 at the punctures: `[gauge] initial_lapse = "one"`; the XCTS solve's own lapse is not).
fn punctures_placed(rf: &RunFile, r: &RefinedTree) -> Result<(), String> {
    let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
    match &rf.initial_data {
        InitialDataSpec::Punctures(..) => punctures_off_grid(r, &rf.initial_data.puncture_positions(), Some(lapse)),
        InitialDataSpec::Xcts(spec) if spec.star.is_none() => punctures_off_grid(r, &rf.initial_data.puncture_positions(), xcts_gauge(spec, lapse)),
        _ => Ok(()),
    }
}

/// What `roemer check` reports: levels, points, memory, observers.
pub fn describe(rf: &RunFile) -> String {
    let g = &rf.grid;
    let n_punct = rf.initial_data.follow_positions().len();
    let pts = total_points(rf);
    let mut s = format!(
        "{} level(s) of {}³, spacing {:.4} … {:.4}, half-width {:.3} … {:.3}, {:.3} M points, about {:.2} GB",
        g.levels,
        g.points,
        g.spacing,
        g.spacing / (1u64 << (g.levels - 1)) as f64,
        (g.points - 1) as f64 / 2.0 * g.spacing,
        (g.points - 1) as f64 / 2.0 * g.spacing / (1u64 << (g.levels - 1)) as f64,
        pts as f64 / 1e6,
        // about nine copies of the 22 fields per point (state, RK4 stages, the parent states for the bands)
        pts as f64 * 22.0 * 8.0 * 9.0 / 1e9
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
        if rf.evolution.device == "gpu" {
            let (per_point, shared) = refined_fluid::gpu_doubles(rf.evolution.cowling);
            let largest = g.points.max(if g.chains_from.is_some() { g.chain_points.max(g.common_points) } else { 0 }).pow(3);
            let gb = (pts as f64 * per_point + largest as f64 * shared) * 8.0 / 1e9;
            // the failure ring, once a horizon exists: the finest boxes (one per star with chains, before they merge)
            let (fine_n, fine_boxes) = match g.chains_from {
                Some(c) if c < g.levels => (g.chain_points, n_punct.max(1)),
                _ => (g.points_of_level(g.levels - 1), 1),
            };
            let ring = refined_fluid::gpu_ring_doubles(rf.evolution.cowling, fine_n, fine_boxes) * 8.0 / 1e9;
            s += &format!("; on the GPU about {gb:.2} GB of its memory, {:.2} GB with the failure ring kept once a horizon exists (switched off, with a line in the log, if the card lacks it)", gb + ring);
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
    if let Some(eos) = rf.initial_data.fluid_eos() {
        s += &format!("; equation of state: {}", eos.describe());
    }
    s += &format!("; t_end {}, dt {}; observers: {}", rf.evolution.t_end, rf.evolution.courant * g.spacing, rf.observe.iter().map(|o| o.kind.as_str()).collect::<Vec<_>>().join(", "));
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
        if let Ok(spec) = crate::fields_output::FieldsSpec::parse(o, g.levels, star) {
            let (bytes, n) = crate::fields_output::disk_estimate(&spec, &boxes, o.every, rf.evolution.t_end);
            s += &format!(
                "; 3D output (observer {}): about {:.1} MB per output × {n} outputs = {:.2} GB",
                i + 1,
                bytes / 1e6,
                bytes * n as f64 / 1e9
            );
        }
    }
    if let InitialDataSpec::Lorene(spec) = &rf.initial_data {
        let gauge = if spec.gauge_from_data { "lapse and shift from the data set" } else { "standard initial gauge ([gauge] initial_lapse, zero shift)" };
        s += &match crate::lorene::LoreneData::read(std::path::Path::new(&spec.file)) {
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
            if x.solved_gauge { "from the solve" } else { "standard ([gauge] initial_lapse, zero shift)" }
        );
    }
    s
}

/// How [`run_with`] runs: checkpointing, the GPU steppers a program supplies, a study's refinement tagger.
#[derive(Clone, Debug)]
pub struct RunOptions {
    /// Minutes between checkpoints (written atomically to `<out>/checkpoints/<name>.ckpt`, the
    /// previous one kept as `.prev`); a run started again resumes from it.
    pub checkpoint_minutes: f64,
    /// Stop (with a checkpoint) after this many coarse steps: for tests of stop and resume.
    pub stop_after_steps: Option<usize>,
    /// The GPU stepper for stars (`[evolution] device = "gpu"`), supplied by a program that links the
    /// GPU crate (`roemer`: `numerical_relativity_gpu::star_stepper`).
    pub star_gpu: Option<StarStepperFactory>,
    /// The GPU stepper for every other run (`[evolution] device = "gpu"`: a refined hierarchy, e.g.
    /// black holes), supplied by a program that links the GPU crate (`roemer`:
    /// `numerical_relativity_gpu::refined_stepper`).
    pub refined_gpu: Option<RefinedStepperFactory>,
    /// The GPU stepper for stars on refined levels (`[evolution] device = "gpu"` with a refined fluid run, roadmap
    /// 5f), supplied by a program that links the GPU crate (`roemer`: `numerical_relativity_gpu::fluid_tree_stepper`).
    pub refined_fluid_gpu: Option<RefinedFluidStepperFactory>,
    /// Tags for adaptive refinement (`[grid] adaptive = true`) set by a study or a matter model (roadmap
    /// 7f), added to the criterion's and the punctures'.
    pub tagger: Option<SharedTagger>,
    /// Branch from this checkpoint of another run (`roemer run --from CHECKPOINT FILE`): the state at the
    /// checkpoint's time with this run file's numerics ([`crate::checkpoint::identity_v1::check_branch`]); a fresh output from that time on. Only when the
    /// run has no checkpoint of its own (else it resumes from that one). Refined fluid runs only.
    pub branch_from: Option<std::path::PathBuf>,
}

impl Default for RunOptions {
    fn default() -> Self {
        Self { checkpoint_minutes: 15.0, stop_after_steps: None, star_gpu: None, refined_gpu: None, refined_fluid_gpu: None, tagger: None, branch_from: None }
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

/// A star evolved elsewhere than in the processor objects (on the GPU), equal to them bit for bit.
pub trait StarStepper {
    /// One TVD RK3 step (coupled, or the fluid alone for a Cowling run).
    fn step(&mut self, dt: f64) -> Result<(), String>;
    /// Copy the current state into the processor objects (grid and fluid), for observers and
    /// checkpoints.
    fn download_into(&mut self, fz: &mut crate::fluid3d::FluidZ4c) -> Result<(), String>;
    /// Whether the fluid's excision has acted since the stepper was made, as `Fluid3d::excised`.
    fn excised(&self) -> bool;
    /// Set the radius of the excised region, as `Fluid3d::excision_radius`.
    fn set_excision_radius(&mut self, r: f64);
}

/// A refined hierarchy evolved elsewhere than in the processor objects (on the GPU), equal to them bit
/// for bit. The runner copies back only what it needs: the shift for puncture tracking at every step,
/// level 0 at every step when a Ψ₄ flux is accumulated, everything for observers and checkpoints.
pub trait RefinedStepper {
    /// One coarse step (finer levels take 2^l steps), as `RefinedTree::step`.
    fn step(&mut self, dt: f64, params: &crate::z4c::Z4cParams, eps_ko: f64) -> Result<(), String>;
    /// Copy the whole state into `r` (fields of every box, time, time history).
    fn download_into(&mut self, r: &mut RefinedTree) -> Result<(), String>;
    /// Copy the fields of the boxes of level `l` into `r.levels[l]`.
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> Result<(), String>;
    /// Copy the shift β^i of every box into `r` (the other fields stay as they are).
    fn download_shift(&mut self, r: &mut RefinedTree) -> Result<(), String>;
    /// Replace the state by `r`'s (after moving or merging boxes on the processor).
    fn upload_from(&mut self, r: &RefinedTree) -> Result<(), String>;
    /// Move the boxes of levels `from`.. toward `target` as `r.follow_to(from, target)` would, keeping `r`'s
    /// layout (centres, parents, time history) in step; `r`'s fields may be left stale (the runner downloads
    /// before it reads them). Returns whether anything moved. This default goes through the processor:
    /// download everything, follow there, upload everything.
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> Result<bool, String> {
        self.download_into(r)?;
        let changed = r.follow_to(from, target)?;
        self.upload_from(r)?;
        Ok(changed)
    }
    /// Regrid with `regrid` (an adaptive run: [`RefinedTree::regrid`] with the run's tags) as on the processor:
    /// download everything, regrid `r`, upload when the layout changed. The default goes through the
    /// processor, so the result equals the processor's bit for bit; it costs a whole-state download every
    /// regrid and an upload when the boxes change.
    fn regrid(&mut self, r: &mut RefinedTree, regrid: &mut dyn FnMut(&mut RefinedTree) -> Result<crate::refinement_tree::RegridReport, String>) -> Result<crate::refinement_tree::RegridReport, String> {
        self.download_into(r)?;
        let report = regrid(r)?;
        if report.changed {
            self.upload_from(r)?;
        }
        Ok(report)
    }
}

/// Makes a [`RefinedStepper`] from the processor hierarchy (the state to start from).
pub type RefinedStepperFactory = fn(&RefinedTree) -> Result<Box<dyn RefinedStepper>, String>;

/// Makes a [`StarStepper`] from the processor objects (the state to start from) and the Cowling flag.
pub type StarStepperFactory = fn(&crate::fluid3d::FluidZ4c, bool) -> Result<Box<dyn StarStepper>, String>;

/// Stars on refined levels (a [`crate::fluid_tree::FluidTree`], roadmap 5f) evolved elsewhere than in the processor
/// objects (on the GPU), equal to them bit for bit. The runner copies back what it needs: every cell's D and ρ
/// after every step when the stars are tracked (their centres of rest mass are summed on the processor, in its
/// order), everything for observers and checkpoints; box moves go through the processor objects.
pub trait RefinedFluidStepper {
    /// One coarse step (finer levels take 2^l steps), as `FluidTree::step`.
    fn step(&mut self, dt: f64) -> Result<(), String>;
    /// Copy the whole state into `ft` (every box's spacetime, time history, conserved and primitive variables, the
    /// time); its layout must be the stepper's.
    fn download_into(&mut self, ft: &mut crate::fluid_tree::FluidTree) -> Result<(), String>;
    /// Copy only D and ρ of every cell (`u[·][0]`, `q[·][0]`) into `ft`, for `FluidTree::centre_of_mass`; the
    /// other values of `ft` are left as they were (stale until the next [`Self::download_into`]).
    fn download_density(&mut self, ft: &mut crate::fluid_tree::FluidTree) -> Result<(), String>;
    /// Replace the state by `ft`'s (layout included, after boxes moved or merged on the processor).
    fn upload_from(&mut self, ft: &crate::fluid_tree::FluidTree) -> Result<(), String>;
    /// Move the boxes of levels `from`.. toward `target` as `ft.follow_to(from, target)` would and keep `ft`'s
    /// layout in step. Returns whether anything moved. This default goes through the processor: when boxes move,
    /// download everything, follow and rebuild the fluids there, upload everything.
    fn follow(&mut self, ft: &mut crate::fluid_tree::FluidTree, from: usize, target: FollowTarget) -> Result<bool, String> {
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
    /// The rest-mass budget since the start of the run, as `FluidTree::budget` ([`crate::fluid_budget`]).
    fn budget(&self) -> crate::fluid_budget::FluidBudget {
        crate::fluid_budget::FluidBudget::default()
    }
    /// A note for the run's log, once (e.g. the failure ring switched off for lack of device memory).
    fn take_note(&mut self) -> Option<String> {
        None
    }
    /// Set the hydro-excision of every box, as `FluidTree::set_excision`.
    fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]);
    /// Keep the finest boxes' states after each of their last `depth` fine steps (0: none) for the failure
    /// snapshot, as `FluidTree::ring` ([`crate::failure::FailureRing`]).
    fn set_failure_ring(&mut self, _depth: usize) {}
    /// The ring's states, oldest first ([`Self::set_failure_ring`]).
    fn failure_ring(&mut self) -> Result<Vec<crate::failure::BoxState>, String> {
        Ok(Vec::new())
    }
}

/// Makes a [`RefinedFluidStepper`] from the processor objects (the state to start from; its Cowling and refluxing
/// flags, gauge parameters and dissipation are the run's).
pub type RefinedFluidStepperFactory = fn(&crate::fluid_tree::FluidTree) -> Result<Box<dyn RefinedFluidStepper>, String>;

/// A little-endian byte stream for checkpoints.
struct Ck(Vec<u8>);
impl Ck {
    fn u64(&mut self, v: u64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn f64s(&mut self, v: &[f64]) {
        self.u64(v.len() as u64);
        for x in v {
            self.0.extend_from_slice(&x.to_le_bytes());
        }
    }
    fn bytes(&mut self, v: &[u8]) {
        self.u64(v.len() as u64);
        self.0.extend_from_slice(v);
    }
}
struct CkRead<'a>(&'a [u8], usize);
impl CkRead<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8], String> {
        let s = self.0.get(self.1..self.1 + n).ok_or("checkpoint is truncated")?;
        self.1 += n;
        Ok(s)
    }
    fn u64(&mut self) -> Result<u64, String> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn f64s(&mut self) -> Result<Vec<f64>, String> {
        let n = self.u64()? as usize;
        let b = self.take(8 * n)?;
        Ok(b.chunks(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
    }
    fn bytes(&mut self) -> Result<Vec<u8>, String> {
        let n = self.u64()? as usize;
        Ok(self.take(n)?.to_vec())
    }
}
const CK_MAGIC: &[u8; 8] = b"NRCKPT05";
/// Earlier formats, still read: 04 (without the common-horizon search state), 03 (also one box per level), 02
/// (also without the horizon surfaces).
const CK_MAGIC_04: &[u8; 8] = b"NRCKPT04";
const CK_MAGIC_03: &[u8; 8] = b"NRCKPT03";
const CK_MAGIC_02: &[u8; 8] = b"NRCKPT02";

/// The mutable state of a run between steps.
struct RunState {
    step: usize,
    tracked: Vec<[f64; 3]>,
    guesses: Vec<f64>,
    next: Vec<f64>,
    flux_states: Vec<Option<(Vec<f64>, f64)>>,
    /// Per observer: the last common horizon found (its Y_lm coefficients), the next search's start.
    horizon_coefs: Vec<Option<Vec<f64>>>,
    /// Per observer: when the common-horizon search runs again.
    common_search: Vec<CommonSearch>,
}

/// When a common-horizon observer searches (roadmap 3v-f). A search that finds nothing tries five starting
/// surfaces and costs as much as tens of successful ones, and before the common horizon forms every search
/// fails. So after a failed search the next one waits until the punctures have come closer: their separation
/// below `retry_shrink` times the separation at the failed search (observer key, off by default: every output
/// searches, so the first common horizon is found as early as possible; 0.9 skipped the search that would have found
/// the head-on collision's horizon at t = 6.0). Once a common horizon has been found, every output searches again
/// (from the last surface), as before.
#[derive(Clone, Copy, Debug, PartialEq)]
enum CommonSearch {
    /// No search has failed yet: search (once the punctures are within `max_separation`).
    Open,
    /// The last search failed: search again once the separation is below this.
    Below(f64),
    /// A common horizon has been found: search at every output.
    Found,
}

impl CommonSearch {
    /// Whether to search at puncture separation `sep`.
    fn due(self, sep: f64) -> bool {
        match self {
            CommonSearch::Below(s) => sep < s,
            CommonSearch::Open | CommonSearch::Found => true,
        }
    }

    /// The state after a search at separation `sep` that found a horizon or not.
    fn after(self, found: bool, sep: f64, retry_shrink: f64) -> Self {
        match (found, self) {
            (true, _) | (false, CommonSearch::Found) => CommonSearch::Found,
            (false, _) => CommonSearch::Below(retry_shrink * sep),
        }
    }
}

fn save_checkpoint(path: &Path, identity: &str, r: &RefinedTree, st: &RunState, out: &RunOutput) -> Result<(), String> {
    let mut c = Ck(CK_MAGIC.to_vec());
    c.bytes(identity.as_bytes());
    c.u64(st.step as u64);
    c.f64s(&[r.t]);
    // the layout: per level the number of boxes, per box its points, centre and parent
    c.u64(r.levels.len() as u64);
    for level in &r.levels {
        c.u64(level.len() as u64);
        for node in level {
            c.u64(node.grid.n() as u64);
            c.f64s(&node.origin);
            c.u64(node.parent as u64);
        }
    }
    for (l, level) in r.levels.iter().enumerate() {
        for i in 0..level.len() {
            match r.older(l, i) {
                Some(v) => {
                    c.u64(1);
                    c.f64s(v);
                }
                None => c.u64(0),
            }
        }
    }
    for node in r.levels.iter().flatten() {
        c.f64s(node.grid.raw());
    }
    c.f64s(&st.tracked.iter().flatten().copied().collect::<Vec<_>>());
    c.f64s(&st.guesses);
    c.f64s(&st.next);
    for f in &st.flux_states {
        match f {
            Some((v, e)) => {
                c.u64(1);
                c.f64s(v);
                c.f64s(&[*e]);
            }
            None => c.u64(0),
        }
    }
    for h in &st.horizon_coefs {
        match h {
            Some(v) => {
                c.u64(1);
                c.f64s(v);
            }
            None => c.u64(0),
        }
    }
    for cs in &st.common_search {
        match cs {
            CommonSearch::Open => c.u64(0),
            CommonSearch::Below(s) => {
                c.u64(1);
                c.f64s(&[*s]);
            }
            CommonSearch::Found => c.u64(2),
        }
    }
    c.bytes(&out.to_bytes()?);
    write_checkpoint(path, &c.0)
}

fn load_checkpoint(path: &Path, identity: &[String; 2], r: &mut RefinedTree, n_obs: usize) -> Result<Option<(RunState, RunOutput)>, String> {
    let Ok(bytes) = std::fs::read(path) else { return Ok(None) };
    let mut c = CkRead(&bytes, 0);
    let magic = c.take(8)?.to_vec();
    let (v5, v3) = (magic == CK_MAGIC, magic == CK_MAGIC_03);
    let v4 = v5 || magic == CK_MAGIC_04;
    if !v4 && !v3 && magic != CK_MAGIC_02 {
        return Err(format!("{}: not a format-2 checkpoint", path.display()));
    }
    if !same_run(&c.bytes()?, identity) {
        return Err(format!("{}: written by a different run file; remove it to start again", path.display()));
    }
    let step = c.u64()? as usize;
    let t = c.f64s()?[0];
    if v4 {
        let n_levels = c.u64()? as usize;
        let mut layout = Vec::new();
        for _ in 0..n_levels {
            let k = c.u64()? as usize;
            let mut boxes = Vec::new();
            for _ in 0..k {
                let n = c.u64()? as usize;
                let o = c.f64s()?;
                let parent = c.u64()? as usize;
                boxes.push((n, [o[0], o[1], o[2]], parent));
            }
            layout.push(boxes);
        }
        r.set_layout(&layout)?;
        for (l, boxes) in layout.iter().enumerate() {
            for i in 0..boxes.len() {
                let v = if c.u64()? == 1 { Some(c.f64s()?) } else { None };
                r.set_older(l, i, v);
            }
        }
    } else {
        // one box per level: the origins, then each level's time history
        let o = c.f64s()?;
        for (l, v) in o.chunks(3).enumerate() {
            r.levels.get_mut(l).ok_or("checkpoint: the levels differ from the run file")?[0].origin = [v[0], v[1], v[2]];
        }
        for l in 0..r.levels.len() {
            let v = if c.u64()? == 1 { Some(c.f64s()?) } else { None };
            r.set_older(l, 0, v);
        }
    }
    for node in r.levels.iter_mut().flatten() {
        let v = c.f64s()?;
        if v.len() != node.grid.raw().len() {
            return Err("checkpoint: grid sizes differ".into());
        }
        node.grid.raw_mut().copy_from_slice(&v);
    }
    r.t = t;
    let tr = c.f64s()?;
    let tracked = tr.chunks(3).map(|v| [v[0], v[1], v[2]]).collect();
    let guesses = c.f64s()?;
    let next = c.f64s()?;
    let mut flux_states = Vec::new();
    for _ in 0..n_obs {
        flux_states.push(if c.u64()? == 1 { Some((c.f64s()?, c.f64s()?[0])) } else { None });
    }
    let mut horizon_coefs = vec![None; n_obs];
    if v3 || v4 {
        for h in horizon_coefs.iter_mut() {
            *h = if c.u64()? == 1 { Some(c.f64s()?) } else { None };
        }
    }
    let mut common_search = vec![CommonSearch::Open; n_obs];
    if v5 {
        for cs in common_search.iter_mut() {
            *cs = match c.u64()? {
                0 => CommonSearch::Open,
                1 => CommonSearch::Below(c.f64s()?[0]),
                _ => CommonSearch::Found,
            };
        }
    }
    let out = RunOutput::from_bytes(c.bytes()?)?;
    Ok(Some((RunState { step, tracked, guesses, next, flux_states, horizon_coefs, common_search }, out)))
}

/// Wall-clock time per phase of a run (roadmap 3v-a): reported in the log at the end and stored in the output as
/// the attribute `timing`, so that where the time goes is known before anything is optimised. On the GPU the
/// steps are asynchronous: their time is counted where the processor waits for them (a download or the next
/// launch), mostly under "evolution" and "download". (The fluid runner is not timed yet.)
#[derive(Default)]
struct PhaseTimes(Vec<(String, f64)>);

impl PhaseTimes {
    /// Add the time since `since` to `phase`.
    fn add(&mut self, phase: &str, since: std::time::Instant) {
        let dt = since.elapsed().as_secs_f64();
        match self.0.iter_mut().find(|(p, _)| p == phase) {
            Some(e) => e.1 += dt,
            None => self.0.push((phase.to_string(), dt)),
        }
    }

    /// One entry per phase, largest first, with its share of `total` seconds.
    fn report(&self, total: f64) -> String {
        let mut v = self.0.clone();
        v.sort_by(|a, b| b.1.total_cmp(&a.1));
        let counted: f64 = v.iter().map(|e| e.1).sum();
        v.push(("other".into(), (total - counted).max(0.0)));
        v.iter().map(|(p, t)| format!("{p}: {t:.1} s ({:.1}%)", 100.0 * t / total.max(1e-9))).collect::<Vec<_>>().join("; ")
    }
}

/// Run `rf` with checkpoints every 15 minutes; see [`run_with`].
pub fn run(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], log: impl FnMut(&str)) -> Result<(), String> {
    run_with(rf, name, out_dir, attrs, &RunOptions::default(), log)
}

/// Run `rf`, writing `out_dir/<name>.h5`; resumes from `out_dir/checkpoints/<name>.ckpt` if a
/// checkpoint of the same run file exists (written on either device: [`checkpoint_identities`]), and removes it
/// when the run is complete.
pub fn run_with(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> Result<(), String> {
    if rf.initial_data.is_star() {
        // one level (`tov`, `xcts` with a star): the vertex-centred fluid; refined levels or `stars`: the cell-centred
        // fluid on every box (roadmap 5f)
        if refined_fluid_run(rf) {
            return refined_fluid::run_refined_fluid(rf, name, out_dir, attrs, opts, log);
        }
        if opts.branch_from.is_some() {
            return Err("--from: branching from a checkpoint is available for stars on refined levels (a refined fluid run); this is a one-level star".into());
        }
        return run_fluid(rf, name, out_dir, attrs, opts, log);
    }
    if opts.branch_from.is_some() {
        return Err("--from: branching from a checkpoint is available for stars on refined levels (a refined fluid run); this is a vacuum run".into());
    }
    validate(rf)?;
    std::fs::create_dir_all(out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| format!("{}: {e}", ck_dir.display()))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = checkpoint_identities(rf);
    let tagger: Option<&dyn RefinementTagger> = opts.tagger.as_ref().map(|t| &*t.0);
    let mut r = build_with(rf, tagger)?;
    punctures_placed(rf, &r)?;
    let punctures = rf.initial_data.puncture_positions();
    let mut tracked = punctures.clone();
    let total_mass = rf.initial_data.puncture_mass();
    let mut out = RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    // declare the series
    let names: Vec<String> = rf
        .observe
        .iter()
        .enumerate()
        .map(|(i, o)| if rf.observe.iter().filter(|p| p.kind == o.kind).count() > 1 { format!("{}_{}", o.kind, i + 1) } else { o.kind.clone() })
        .collect();
    // 3D output (`fields`): one HDF5 file per output and an XDMF file, described by two series in `out`
    let fobs: Vec<Option<crate::fields_output::FieldsObserver>> = rf
        .observe
        .iter()
        .zip(&names)
        .map(|(o, n)| (o.kind == "fields").then(|| crate::fields_output::FieldsObserver::new(o, n, name, out_dir, r.levels.len(), false, rf.grid.centre)).transpose())
        .collect::<Result<_, _>>()?;
    for (o, n) in rf.observe.iter().zip(&names) {
        if o.kind == "fields" {
            continue;
        }
        let cols: Vec<String> = match o.kind.as_str() {
            "constraints" => vec!["t".into(), "H_rms".into(), "M_rms".into()],
            "adm" => vec!["t".into(), "M_ADM".into(), "J_z".into()],
            "horizon" => ["t", "M_irr", "mean_radius", "residual", "J_x", "J_y", "J_z", "M_H", "chi", "J_akv", "lambda_akv", "M_2", "M_3", "M_4", "J_2", "J_3", "J_4"].map(String::from).to_vec(),
            "track" => std::iter::once("t".to_string()).chain((1..=tracked.len()).flat_map(|i| [format!("x{i}"), format!("y{i}"), format!("z{i}")])).collect(),
            "psi4" => vec!["t".into(), "abs_psi4_20".into(), "abs_psi4_22".into(), "E_rad".into()],
            "waves" => waves_columns(o, &r),
            "tracers" => return Err("observer tracers: tracers ride on a fluid (initial_data kind = \"tov\", \"stars\" or \"xcts\" with a star)".into()),
            k => return Err(format!("observer {k}")),
        };
        let refs: Vec<&str> = cols.iter().map(|c| c.as_str()).collect();
        out.declare(n, &refs);
    }
    for f in fobs.iter().flatten() {
        f.declare(&mut out);
    }
    // per-observer state
    let fine = r.levels.len() - 1;
    let mut guesses: Vec<f64> = rf.observe.iter().map(|o| key_f64(o, "r0", 1.0)).collect();
    let mut horizon_coefs: Vec<Option<Vec<f64>>> = vec![None; rf.observe.len()];
    let mut common_search = vec![CommonSearch::Open; rf.observe.len()];
    let mut fluxes: Vec<Option<(crate::sphere::SphereQuadrature, crate::psi4::Psi4Flux, f64)>> = rf
        .observe
        .iter()
        .map(|o| {
            (o.kind == "psi4").then(|| {
                let s = crate::sphere::SphereQuadrature::new(key_f64(o, "radius", 0.8 * half_width(&r, 0)), key_usize(o, "n_theta", 12));
                (s.clone(), crate::psi4::Psi4Flux::new(s), 0.0)
            })
        })
        .collect();
    let dt = rf.evolution.courant * rf.grid.spacing;
    let steps = (rf.evolution.t_end / dt).round() as usize;
    let mut next: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut first = 0usize;
    if let Some((st, saved)) = load_checkpoint(&ck_path, &identity, &mut r, rf.observe.len())? {
        log(&format!("{name}: resuming at step {} (t = {})", st.step, st.step as f64 * dt));
        first = st.step;
        tracked = st.tracked;
        guesses = st.guesses;
        horizon_coefs = st.horizon_coefs;
        common_search = st.common_search;
        next = st.next;
        for (f, saved_f) in fluxes.iter_mut().zip(st.flux_states) {
            if let (Some(f), Some((v, e))) = (f.as_mut(), saved_f) {
                f.1.restore_state(&v);
                f.2 = e;
            }
        }
        out = saved;
        note_resume(&mut out, attrs, first as f64 * dt);
    }
    // on the GPU the processor hierarchy is brought up to date only where the runner reads it: the
    // shift after every step (tracking), level 0 at every step when a flux is accumulated, all of it
    // for observers and checkpoints; the steps are the same, so the output is the same bit for bit
    let mut gpu = match rf.evolution.device.as_str() {
        "gpu" => {
            let make = opts.refined_gpu.ok_or("[evolution] device = \"gpu\": this program has no GPU stepper (use roemer)")?;
            log(&format!("{name}: evolving on the GPU"));
            Some(make(&r)?)
        }
        _ => None,
    };
    let start = std::time::Instant::now();
    let mut last_write = std::time::Instant::now();
    let mut last_ck = std::time::Instant::now();
    let mut times = PhaseTimes::default();
    for s in first..=steps {
        let t = s as f64 * dt;
        // checkpoint at the start of a step (before its observations), so a resume repeats nothing
        let stop_now = opts.stop_after_steps.is_some_and(|k| s == k && s > first);
        let ck_due = s > first && (stop_now || last_ck.elapsed().as_secs_f64() > 60.0 * opts.checkpoint_minutes);
        let mut fresh = true;
        if let Some(g) = gpu.as_mut() {
            let obs_due = rf.observe.iter().enumerate().any(|(i, _)| t + 1e-9 >= next[i]);
            fresh = s == first || ck_due || obs_due || s == steps;
            let t0 = std::time::Instant::now();
            if s > first {
                if fresh {
                    g.download_into(&mut r)?;
                } else if fluxes.iter().any(|f| f.is_some()) {
                    g.download_level(0, &mut r)?;
                }
            }
            times.add("download", t0);
        }
        // a state that is not finite is never written: the last good checkpoint stays (the check below then
        // stops the run)
        let ck_due = ck_due && {
            let ok = r.levels.iter().flatten().all(|n| n.grid.raw().iter().all(|v| v.is_finite()));
            if !ok {
                log(&format!("{name}: t = {t}: the state is not finite: no checkpoint written (the last one is kept)"));
            }
            ok
        };
        if ck_due {
            let t0 = std::time::Instant::now();
            let st = RunState {
                step: s,
                tracked: tracked.clone(),
                guesses: guesses.clone(),
                horizon_coefs: horizon_coefs.clone(),
                common_search: common_search.clone(),
                next: next.clone(),
                flux_states: fluxes.iter().map(|f| f.as_ref().map(|f| (f.1.checkpoint_state(), f.2))).collect(),
            };
            save_checkpoint(&ck_path, &identity[0], &r, &st, &out)?;
            out.write(&path)?;
            last_ck = std::time::Instant::now();
            times.add("checkpoints", t0);
            if stop_now {
                log(&format!("== {name}: stopped at step {s} with a checkpoint"));
                return Ok(());
            }
        }
        // Ψ₄ is accumulated every step for the energy integral
        let t0 = std::time::Instant::now();
        for f in fluxes.iter_mut().flatten() {
            let c = &r.levels[0][0].grid;
            let psi4 = crate::psi4::sample_psi4(&c.weyl_fields(), c.n(), c.h(), &f.0);
            let (de, _) = f.1.add(&psi4, dt);
            f.2 += de * dt;
        }
        if fluxes.iter().any(|f| f.is_some()) {
            times.add("psi4 flux", t0);
        }
        for (i, o) in rf.observe.iter().enumerate() {
            if t + 1e-9 < next[i] {
                continue;
            }
            next[i] += o.every;
            let t0 = std::time::Instant::now();
            let row: Vec<f64> = match o.kind.as_str() {
                "constraints" => {
                    let l = key_usize(o, "level", fine + 1).clamp(1, fine + 1) - 1;
                    let hw = half_width(&r, l);
                    let c = r.levels[l][0].grid.constraints_in_shell([0.0; 3], key_f64(o, "r_in", 0.0), key_f64(o, "r_out", 0.8 * hw));
                    vec![t, c.hamiltonian_rms, c.momentum_rms]
                }
                "adm" => {
                    let (rad, nt) = (key_f64(o, "radius", 0.8 * half_width(&r, 0)), key_usize(o, "n_theta", 16));
                    vec![t, r.levels[0][0].grid.adm_mass(rad, nt), r.levels[0][0].grid.adm_angular_momentum_z(rad, nt)]
                }
                "horizon" => {
                    let l = key_usize(o, "level", fine + 1).clamp(1, fine + 1) - 1;
                    let centre = match o.integer("puncture") {
                        Some(k) if k >= 1 && k <= tracked.len() => tracked[k - 1],
                        _ => rf.grid.centre,
                    };
                    // the box of this level holding the puncture; for a common horizon the box holding all
                    // punctures (once the chains have merged), else the one at the centre
                    let common_box = (tracked.len() >= 2).then(|| r.levels[l].iter().position(|n| tracked.iter().all(|p| n.contains(*p)))).flatten();
                    let bi = match (o.keys.contains_key("puncture"), common_box) {
                        (false, Some(b)) => b,
                        _ => box_at(&r, l, centre),
                    };
                    let (o_l, grid_l) = (r.levels[l][bi].origin, &r.levels[l][bi].grid);
                    let local = [centre[0] - o_l[0], centre[1] - o_l[1], centre[2] - o_l[2]];
                    let hs = HorizonSettings { l_max: key_usize(o, "l_max", 6), n_theta: 2 * key_usize(o, "l_max", 6) + 2, tol: 1e-7, ..Default::default() };
                    // the common horizon of several punctures (no `puncture` key): from the last surface
                    // found, else from ellipsoids along the punctures' axis (find_common_horizon)
                    // ... and only once the punctures are within `max_separation` (default 3 total masses) of each
                    // other: a common horizon forms well inside that, and a failing search is expensive
                    let sep = tracked.iter().flat_map(|a| tracked.iter().map(move |b| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt())).fold(0.0f64, f64::max);
                    let near = sep <= key_f64(o, "max_separation", 3.0 * total_mass);
                    let common = !o.keys.contains_key("puncture") && tracked.len() >= 2;
                    // ... and after a failed search only once they have come closer (CommonSearch)
                    if common && !(near && common_search[i].due(sep)) {
                        let mut row = vec![f64::NAN; 17];
                        row[0] = t;
                        out.push(&names[i], &row);
                        continue;
                    }
                    let found = if common {
                        let warm = horizon_coefs[i].clone().filter(|c| c.len() == (hs.l_max + 1) * (hs.l_max + 1)).and_then(|c| crate::horizon::find_horizon_from(grid_l, local, c, &hs));
                        warm.or_else(|| {
                            let pl: Vec<[f64; 3]> = tracked.iter().map(|p| [p[0] - o_l[0], p[1] - o_l[1], p[2] - o_l[2]]).collect();
                            crate::horizon::find_common_horizon(grid_l, local, &pl, total_mass, &hs)
                        })
                    } else {
                        find_horizon(grid_l, local, guesses[i] * 1.3, &hs)
                    };
                    if common {
                        horizon_coefs[i] = found.as_ref().map(|h| h.coefficients.clone());
                        // without `retry_shrink` every output searches (no search is skipped, so the first common horizon is found
                        // as early as before); with it, failed searches are retried only once the punctures came closer
                        common_search[i] = match o.number("retry_shrink") {
                            Some(shrink) => common_search[i].after(found.is_some(), sep, shrink),
                            None if found.is_some() => CommonSearch::Found,
                            None => common_search[i],
                        };
                    }
                    match found {
                        Some(h) => {
                            guesses[i] = h.mean_radius;
                            let sp = crate::horizon::horizon_spin(grid_l, &h, hs.n_theta);
                            let (j, mh, chi) = sp.map_or(([f64::NAN; 3], f64::NAN, f64::NAN), |s| (s.angular_momentum, s.mass, s.chi));
                            let mut row = vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, j[0], j[1], j[2], mh, chi];
                            // the approximate Killing vector's spin and the multipoles (basis up to the surface's l_max)
                            match crate::horizon::horizon_akv(grid_l, &h, hs.n_theta, hs.l_max, 4) {
                                Some(ak) => row.extend([ak.angular_momentum, ak.lambda[0], ak.mass_multipoles[2], ak.mass_multipoles[3], ak.mass_multipoles[4], ak.spin_multipoles[2], ak.spin_multipoles[3], ak.spin_multipoles[4]]),
                                None => row.extend([f64::NAN; 8]),
                            }
                            row
                        }
                        None => {
                            let mut row = vec![f64::NAN; 17];
                            row[0] = t;
                            row
                        }
                    }
                }
                "track" => std::iter::once(t).chain(tracked.iter().flat_map(|p| *p)).collect(),
                "fields" => {
                    // every box of every level (the observer keeps the levels it was asked for)
                    let views: Vec<crate::fields_output::BoxView> = r
                        .levels
                        .iter()
                        .enumerate()
                        .flat_map(|(l, level)| level.iter().enumerate().map(move |(b, node)| crate::fields_output::BoxView { level: l, index: b, grid: &node.grid, origin: node.origin, fluid: None, source: None }))
                        .collect();
                    fobs[i].as_ref().unwrap().observe(&mut out, t, &views)?;
                    times.add("observer fields", t0);
                    continue;
                }
                "waves" => waves_row(o, &r, t),
                "psi4" => {
                    let f = fluxes[i].as_ref().unwrap();
                    let c = &r.levels[0][0].grid;
                    let psi4 = crate::psi4::sample_psi4(&c.weyl_fields(), c.n(), c.h(), &f.0);
                    let m = |l: i64, mm: i64| {
                        let v = crate::psi4::psi4_mode(&f.0, &psi4, l, mm);
                        (v[0] * v[0] + v[1] * v[1]).sqrt()
                    };
                    vec![t, m(2, 0), m(2, 2), f.2]
                }
                _ => unreachable!(),
            };
            out.push(&names[i], &row);
            times.add(&format!("observer {}", o.kind), t0);
        }
        if s % 10 == 0 {
            log(&format!("{name}: t = {t:.3} / {} ({:.0} s)", rf.evolution.t_end, start.elapsed().as_secs_f64()));
        }
        let finite = !fresh || r.levels.iter().flatten().all(|n| n.grid.raw().iter().all(|v| v.is_finite()));
        if !finite {
            out.set_attr("result", &format!("non-finite state at t = {t}"));
            out.write(&path)?;
            return Err(format!("non-finite state at t = {t}"));
        }
        if last_write.elapsed().as_secs() > 300 {
            let t0 = std::time::Instant::now();
            out.write(&path)?;
            last_write = std::time::Instant::now();
            times.add("output", t0);
        }
        if s < steps {
            let t0 = std::time::Instant::now();
            match gpu.as_mut() {
                Some(g) => {
                    g.step(dt, &rf.gauge.params, rf.evolution.dissipation)?;
                    if !tracked.is_empty() {
                        g.download_shift(&mut r)?;
                    }
                }
                None => r.step(dt, &rf.gauge.params, rf.evolution.dissipation),
            }
            times.add("evolution", t0);
            let t0 = std::time::Instant::now();
            // a puncture that leaves every box, or whose position is no longer finite, means the shift has blown up
            // (e.g. a puncture very close to a grid point): the run ends with a plain message and its output
            for (k, p) in tracked.iter_mut().enumerate() {
                match r.try_track(*p, dt) {
                    Some(x) if x.iter().all(|v| v.is_finite()) && r.levels[0].iter().any(|n| n.contains(x)) => *p = x,
                    x => {
                        let t_now = (s + 1) as f64 * dt;
                        let e = format!(
                            "puncture {} moved from {:?} to {} at t = {t_now}: the shift has blown up (the run is unstable; check the puncture's place relative to the grid points, the gauge and the resolution)",
                            k + 1,
                            p,
                            x.map_or("outside every box".to_string(), |x| format!("{x:?}"))
                        );
                        out.set_attr("result", &format!("failed: {e}"));
                        out.write(&path)?;
                        return Err(e);
                    }
                }
            }
            // moving boxes: the refined levels follow their target, or with chains each box its punctures
            // (whole parent cells at a time, merged when they meet); on the GPU the stepper moves its data
            // (`RefinedStepper::follow`) and `r` keeps only the layout current: its fields are downloaded
            // before the next use (`fresh` above), the shift for tracking after every step
            let t_now = (s + 1) as f64 * dt;
            let follow = if let Some(from) = rf.grid.chains_from {
                Some((from, FollowTarget::Punctures(&tracked)))
            } else if let Some(f) = rf.grid.follow {
                let point = match f {
                    crate::runfile::Follow::Puncture(k) => tracked[k - 1],
                    crate::runfile::Follow::Mean => {
                        let k = tracked.len() as f64;
                        std::array::from_fn(|a| tracked.iter().map(|p| p[a]).sum::<f64>() / k)
                    }
                };
                Some((rf.grid.follow_from, FollowTarget::Point(point)))
            } else {
                None
            };
            if let Some((from, target)) = follow {
                if r.needs_follow_to(from, target) {
                    let before: Vec<usize> = r.levels.iter().map(|l| l.len()).collect();
                    match gpu.as_mut() {
                        Some(g) => g.follow(&mut r, from, target),
                        None => r.follow_to(from, target),
                    }
                    .map_err(|e| format!("t = {t_now}: {e}"))?;
                    let after: Vec<usize> = r.levels.iter().map(|l| l.len()).collect();
                    if after != before {
                        log(&format!("{name}: t = {t_now:.3}: boxes merged, now {after:?} per level"));
                    }
                }
            }
            times.add("tracking and moving boxes", t0);
            // adaptive refinement: every regrid_every coarse steps the finer boxes are rebuilt from the
            // criterion and the tags (on the GPU through the processor: download, regrid, upload if changed)
            if let Some(a) = &rf.grid.adaptive
                && (s + 1) % a.regrid_every == 0
            {
                let t0 = std::time::Instant::now();
                let before: Vec<usize> = r.levels.iter().map(|l| l.len()).collect();
                let mut regrid = |r: &mut RefinedTree| regrid_run(a, r, &tracked, tagger);
                let report = match gpu.as_mut() {
                    Some(g) => g.regrid(&mut r, &mut regrid),
                    None => regrid(&mut r),
                }
                .map_err(|e| format!("t = {t_now}: {e}"))?;
                if report.changed {
                    let what = if report.boxes != before { "boxes per level now" } else { "boxes moved or resized," };
                    log(&format!("{name}: t = {t_now:.3}: regridded, {what} {:?}{}", report.boxes, if report.clipped > 0 { format!(" ({} clipped to fit the fixed levels)", report.clipped) } else { String::new() }));
                }
                times.add("regridding", t0);
                times.add("regridding", t0);
            }
        }
    }
    let timing = times.report(start.elapsed().as_secs_f64());
    log(&format!("{name}: time per phase: {timing}"));
    out.set_attr("timing", &timing);
    out.set_attr("result", &format!("completed to t = {}", rf.evolution.t_end));
    out.write(&path)?;
    // the results are on disk: the checkpoint is no longer needed
    remove_checkpoints(&ck_path);
    log(&format!("== {name}: completed in {:.0} s, {}", start.elapsed().as_secs_f64(), path.display()));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The checkpoint identity holds no device (interface review A3): the same for `device = "cpu"` and "gpu", and
    /// it accepts what earlier releases wrote on either (their identity printed the device).
    #[test]
    fn checkpoint_identity_ignores_the_device() {
        let text = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
        let cpu = crate::runfile::parse(text).unwrap();
        let gpu = crate::runfile::parse(&text.replace("t_end = 1.0", "t_end = 1.0\ndevice = \"gpu\"")).unwrap();
        let (ic, ig) = (checkpoint_identities(&cpu), checkpoint_identities(&gpu));
        assert_eq!(ic, ig);
        assert!(same_run(format!("{cpu:?}").as_bytes(), &ig), "a processor checkpoint of an earlier release");
        assert!(same_run(format!("{gpu:?}").as_bytes(), &ic), "a GPU checkpoint of an earlier release");
        let other = crate::runfile::parse(&text.replace("t_end = 1.0", "t_end = 2.0")).unwrap();
        assert!(!same_run(format!("{other:?}").as_bytes(), &ic));
    }

    /// A small single-black-hole run file runs end to end and writes every observer.
    #[test]
    fn runs_a_small_puncture_file() {
        let text = r#"
format = 2
[grid]
spacing = 0.4
points = 25
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.4
[[observe]]
kind = "constraints"
every = 0.2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "horizon"
every = 0.4
puncture = 1
r0 = 0.55
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "adm"
every = 0.4
radius = 3.5
"#;
        let rf = crate::runfile::parse(text).unwrap();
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

    /// A puncture whose horizon does not fit (review 5.4: mass 100 in a box of half-width 8), or is larger than the
    /// finest box around it, is refused; so is, with the initial lapse 1, a puncture closer than half a cell to a grid
    /// point of the finest box holding it (review 5.2: (0.03, 0.02, 0.01) at h = 0.125 crashed), while half a cell
    /// away along each axis, or the pre-collapsed lapse, is accepted. `check_layout` checks all of it without the
    /// initial data.
    #[test]
    fn punctures_that_cannot_work_are_refused() {
        let file = |pos: &str, mass: f64, lapse: &str| {
            format!(
                "format = 2\n[grid]\nspacing = 0.5\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = {mass:?}\nposition = {pos}\n[gauge]\ninitial_lapse = \"{lapse}\"\n[evolution]\nt_end = 1.0\n"
            )
        };
        let check = |pos: &str, mass: f64, lapse: &str| check_layout(&crate::runfile::parse(&file(pos, mass, lapse)).unwrap());
        let e = check("[0.03, 0.02, 0.01]", 1.0, "one").unwrap_err();
        println!("{e}");
        assert!(e.contains("0.30 cells from a grid point of level 3") && e.contains("pre-collapsed"), "{e}");
        check("[0.03, 0.02, 0.01]", 1.0, "pre-collapsed").unwrap();
        check("[0.0625, 0.0625, 0.0625]", 1.0, "one").unwrap();
        assert!(check("[0.0, 0.0, 0.0]", 1.0, "pre-collapsed").unwrap_err().contains("lies on a grid point"));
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
        let rf = crate::runfile::parse("format = 2\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n").unwrap();
        let r = build(&rf).unwrap();
        assert_eq!(r.try_track([0.1, 0.0, 0.0], 0.1), Some([0.1, 0.0, 0.0]));
        assert_eq!(r.try_track([-12530.0, 0.0, 0.0], 0.1), None);
    }

    /// `check` without the data: the memory estimate is the one `describe` prints.
    #[test]
    fn the_memory_estimate_is_what_check_reports() {
        let rf = crate::runfile::parse("format = 2\n[grid]\nspacing = 0.5\npoints = 41\nlevels = 2\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n").unwrap();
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
            let rf = crate::runfile::parse(text).unwrap_or_else(|e| panic!("{e}\n{text}"));
            check_layout(&rf).unwrap_or_else(|e| panic!("{e}\n{text}"));
        }
    }

    /// The run file of the ignored test `a_collapse_continues_past_horizon_formation` (parsed by a quick test, so that it cannot rot unseen).
    const COLLAPSE_RUN: &str = r#"
format = 2
[grid]
spacing = 0.25
points = 49
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 7.993e-3
rho_atm = 1e-10
velocity = -0.05
[evolution]
t_end = 60.0
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.5
"#;

    /// A collapse continues past the formation of the black hole (14 Dec 2026): the unstable star with an inward
    /// kick 0.05·r/R at h = 0.25 (study 2's collapse_vm005_h025 on the processor) used to stop at t = 54.3 with
    /// NaN fluxes next to the puncture. With the hydro-excision (default [fluid] excision_lapse = 0.2, inside the
    /// apparent horizon) it runs on; the horizon first found at t = 41 is the one from before (the excision acts
    /// only after it), and the black hole's mass settles. About 20 minutes with 6 threads.
    #[test]
    #[ignore = "about 20 minutes; run with --ignored"]
    fn a_collapse_continues_past_horizon_formation() {
        let text = COLLAPSE_RUN;
        let rf = crate::runfile::parse(text).unwrap();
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
    /// equilibrium over a short run, and a stop-and-resume equal to the straight run bit for bit.
    #[test]
    fn a_star_from_a_run_file() {
        let text = r#"
format = 2
[grid]
spacing = 0.5
points = 41
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[evolution]
t_end = 1.5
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
            let t = if cowling { text.replace("t_end = 1.5", "t_end = 1.5\ncowling = true") } else { text.to_string() };
            let rf = crate::runfile::parse(&t).unwrap();
            let (a, b) = (base.join(format!("straight{cowling}")), base.join(format!("resumed{cowling}")));
            run(&rf, "star", &a, &[], |_| {}).unwrap();
            run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(5), ..Default::default() }, |_| {}).unwrap();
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
        assert!(refined_fluid_run(&crate::runfile::parse(&text.replace("points = 41", "points = 41\nlevels = 2")).unwrap()));
        // a pressure perturbation: near 1 only
        assert!(crate::runfile::parse(&text.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\npressure_factor = 2.0")).unwrap_err().contains("pressure_factor"));
        let rf = crate::runfile::parse(&text.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\npressure_factor = 0.99")).unwrap();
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
format = 2
[grid]
spacing = 0.5
points = 41
levels = 4
chains_from = 2
chain_points = {chain_points}
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.483
position = [1.53, 0.03, 0.03]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
mass = 0.483
position = [-1.53, 0.03, 0.03]
momentum = [0.0, -0.133, 0.0]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 1.0
"#
            )
        };
        // χ on the finest level around puncture 1, by global coordinates
        let sample = |chain_points: usize| -> Vec<([i64; 3], f64)> {
            let rf = crate::runfile::parse(&text(chain_points)).unwrap();
            let t = build(&rf).unwrap();
            let l = t.levels.len() - 1;
            let b = box_at(&t, l, [1.53, 0.03, 0.03]);
            let node = &t.levels[l][b];
            let (n, h) = (node.grid.n(), node.grid.h());
            let c = (n - 1) / 2;
            let mut out = Vec::new();
            for i in c - 4..=c + 4 {
                for j in c - 4..=c + 4 {
                    for k in c - 4..=c + 4 {
                        let x = [node.origin[0] + crate::boundary::coord(i, n, h), node.origin[1] + crate::boundary::coord(j, n, h), node.origin[2] + crate::boundary::coord(k, n, h)];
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
    /// coarser single boxes `points`; `check` counts it; refused without chains_from ≥ 2 and when not ≡ 1 (mod 4);
    /// absent, the run file's identity (its `Debug` form, in checkpoints) is as before.
    #[test]
    fn a_common_region_of_its_own_size() {
        let text = "format = 2\n[grid]\nspacing = 2.0\npoints = 25\nlevels = 4\nchains_from = 3\nchain_points = 13\ncommon_points = 33\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-3.0, 0.0, 0.0]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [3.0, 0.0, 0.0]\n[evolution]\nt_end = 1.0\n";
        let rf = crate::runfile::parse(text).unwrap();
        let r = layout(&rf).unwrap();
        assert_eq!(r.levels.iter().map(|l| l.iter().map(|nd| nd.grid.n()).collect::<Vec<_>>()).collect::<Vec<_>>(), [vec![25], vec![25], vec![33], vec![13, 13]]);
        assert_eq!((rf.grid.points_of_level(1), rf.grid.points_of_level(2)), (25, 33));
        let d = describe(&rf);
        assert!(d.contains("level 3 (the common region) 33³, half-width 8.000") && d.contains(&format!("{:.3} M points", (2 * 25usize.pow(3) + 33usize.pow(3) + 2 * 13usize.pow(3)) as f64 / 1e6)), "{d}");
        assert!(format!("{rf:?}").contains("common_points: 33"));
        assert!(!format!("{:?}", crate::runfile::parse(&text.replace("common_points = 33\n", "")).unwrap()).contains("common_points"));
        assert!(crate::runfile::parse(&text.replace("common_points = 33", "common_points = 31")).unwrap_err().contains("≡ 1 (mod 4)"));
        assert!(crate::runfile::parse(&text.replace("chains_from = 3", "chains_from = 1")).unwrap_err().contains("chains_from ≥ 2"));
    }

    /// A run file with one chain of boxes per puncture (`chains_from`): the layout as asked, the punctures
    /// tracked through their boxes, and a stop and resume (checkpoint format 05, the box layout and the
    /// common-horizon search state included) equal to the straight run bit for bit.
    #[test]
    fn chains_of_boxes_from_a_run_file() {
        let text = r#"
format = 2
[grid]
spacing = 0.8
points = 29
levels = 3
chains_from = 2
chain_points = 17
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.5
position = [-1.95, 0.05, 0.05]
[[initial_data.puncture]]
mass = 0.5
position = [1.95, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.8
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
every = 0.2
level = 1
l_max = 4
max_separation = 5.0
"#;
        let rf = crate::runfile::parse(text).unwrap();
        let t = build(&rf).unwrap();
        assert_eq!(t.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 1, 2]);
        assert!(describe(&rf).contains("one box of 17³ per puncture"));
        let base = std::env::temp_dir().join(format!("nr_chains_{}", std::process::id()));
        let (a, b) = (base.join("straight"), base.join("resumed"));
        run(&rf, "bbh", &a, &[], |_| {}).unwrap();
        run_with(&rf, "bbh", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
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
        assert!(crate::runfile::parse(&text.replace("chain_points = 17", "chain_points = 17\nfollow = 1")).unwrap_err().contains("leave out follow"));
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
    /// run's output bit for bit. With the punctures' tags (7f) and no criterion the boxes of `chains_from` come back.
    #[test]
    fn adaptive_binary_from_a_run_file() {
        let text = r#"
format = 2
[grid]
spacing = 0.8
points = 29
levels = 3
adaptive = true
regrid_every = 2
criterion = "lapse_gradient"
threshold = 0.05
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.5
position = [-2.95, 0.05, 0.05]
[[initial_data.puncture]]
mass = 0.5
position = [2.95, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 1.6
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 6.0
"#;
        let rf = crate::runfile::parse(text).unwrap();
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
        run_with(&rf, "bbh", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(5), ..Default::default() }, |_| {}).unwrap();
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
        let chains = crate::runfile::parse(&text.replace("criterion = \"lapse_gradient\"\nthreshold = 0.05", "criterion = \"none\"\nchains_from = 2\nchain_points = 9\nbuffer = 0")).unwrap();
        let t = build(&chains).unwrap();
        assert_eq!(t.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 1, 2]);
        for (nd, p) in t.levels[2].iter().zip([[-2.95, 0.05, 0.05], [2.95, 0.05, 0.05]]) {
            assert_eq!(nd.grid.n(), 9);
            assert!((0..3).all(|k| (nd.origin[k] - p[k]).abs() <= 0.4 + 1e-9), "{:?} vs {p:?}", nd.origin);
        }
        // the keys check
        assert!(crate::runfile::parse(&text.replace("adaptive = true", "adaptive = true\nfollow = 1")).unwrap_err().contains("leave out follow"));
        assert!(crate::runfile::parse(&text.replace("adaptive = true\n", "")).unwrap_err().contains("applies to adaptive = true only"));
        assert!(crate::runfile::parse(&text.replace("lapse_gradient", "curl")).unwrap_err().contains("criterion"));
        std::fs::remove_dir_all(&base).ok();
    }

    /// Stop halfway with a checkpoint, resume: the output equals the straight run's bit for bit,
    /// and the checkpoint is removed at the end. A checkpoint of another run file is refused.
    #[test]
    fn stop_and_resume_equals_a_straight_run() {
        let text = r#"
format = 2
[grid]
spacing = 0.4
points = 25
levels = 2
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.8
[[observe]]
kind = "constraints"
every = 0.2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "track"
every = 0.1
[[observe]]
kind = "psi4"
every = 0.2
radius = 3.5
"#;
        let rf = crate::runfile::parse(text).unwrap();
        let base = std::env::temp_dir().join(format!("nr_resume_{}", std::process::id()));
        let (a, b) = (base.join("straight"), base.join("resumed"));
        run(&rf, "bh", &a, &[], |_| {}).unwrap();
        run_with(&rf, "bh", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(4), ..Default::default() }, |_| {}).unwrap();
        assert!(b.join("checkpoints/bh.ckpt").exists());
        // another run file must not resume from it
        let other = crate::runfile::parse(&text.replace("t_end = 0.8", "t_end = 1.2")).unwrap();
        assert!(run(&other, "bh", &b, &[], |_| {}).unwrap_err().contains("different run file"));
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

    /// BSSN from a run file (`[gauge] scheme = "bssn"`, roadmap 2g-b): the scheme is read, κ₁ = κ₂ = 0 and a κ key is
    /// refused; on a binary with chains of boxes Θ stays exactly 0 on every box (BSSN does not evolve it) while the
    /// other fields move away from the Z4c evolution of the same data.
    #[test]
    fn bssn_from_a_run_file() {
        let text = "format = 2\n[grid]\nspacing = 0.8\npoints = 29\nlevels = 3\nchains_from = 2\nchain_points = 17\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-1.95, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [1.95, 0.05, 0.05]\nmomentum = [0.0, -0.1, 0.0]\n[gauge]\ninitial_lapse = \"pre-collapsed\"\nscheme = \"bssn\"\neta = 2.0\n[evolution]\nt_end = 1.0\n";
        let rf = crate::runfile::parse(text).unwrap();
        let p = rf.gauge.params;
        assert!(p.scheme == crate::z4c::Scheme::Bssn && p.kappa1 == 0.0 && p.kappa2 == 0.0 && p.eta == 2.0);
        for k in ["kappa1 = 0.02", "kappa2 = 0.0"] {
            let e = crate::runfile::parse(&text.replace("eta = 2.0", k)).unwrap_err();
            assert!(e.contains("no constraint damping"), "{e}");
        }
        assert!(crate::runfile::parse(&text.replace("\"bssn\"", "\"bsn\"")).unwrap_err().contains("(z4c, ccz4, z4cc, bssn)"));
        let z4c = crate::runfile::parse(&text.replace("scheme = \"bssn\"\n", "")).unwrap();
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
                for (pb, pz) in rb.chunks(crate::z4c::Z4C_FIELDS).zip(rz.chunks(crate::z4c::Z4C_FIELDS)) {
                    theta_b = theta_b.max(pb[crate::z4c::Z_THETA].abs());
                    theta_z = theta_z.max(pz[crate::z4c::Z_THETA].abs());
                    at_diff = at_diff.max((pb[crate::z4c::Z_AT] - pz[crate::z4c::Z_AT]).abs());
                }
            }
        }
        println!("after 4 coarse steps: max |Θ| BSSN {theta_b:e}, Z4c {theta_z:.2e}; max |ΔÃ_xx| {at_diff:.2e}");
        assert_eq!(theta_b, 0.0, "BSSN must keep Θ = 0");
        assert!(theta_z > 1e-8 && at_diff > 1e-8, "the schemes should differ");
    }

    /// The run file of the ignored test `a_single_puncture_with_bssn` (parsed by a quick test, so that it cannot rot unseen).
    const BSSN_PUNCTURE_RUN: &str = r#"
format = 2
[grid]
spacing = 1.6
points = 25
levels = 5
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
scheme = "bssn"
[evolution]
t_end = 60.0
[[observe]]
kind = "constraints"
every = 5.0
level = 3
r_in = 2.0
r_out = 4.0
[[observe]]
kind = "horizon"
every = 10.0
puncture = 1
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
        run(&crate::runfile::parse(text).unwrap(), "bh", &dir, &[], |_| {}).unwrap();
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
        let text = "format = 2\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.05, 0.05, 0.05]\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"horizon\"\npuncture = 1\nr0 = 0.7\n";
        let err = validate(&crate::runfile::parse(text).unwrap()).unwrap_err();
        assert!(err.contains("lower r0"), "{err}");
        assert!(validate(&crate::runfile::parse(&text.replace("r0 = 0.7", "r0 = 0.55")).unwrap()).is_ok());
    }

    #[test]
    fn refuses_a_puncture_on_a_grid_point() {
        let text = "format = 2\n[grid]\nspacing = 0.4\npoints = 25\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\n[evolution]\nt_end = 1.0\n";
        let err = build(&crate::runfile::parse(text).unwrap()).err().unwrap();
        assert!(err.contains("lies on a grid point"), "{err}");
    }

    /// `solver = "spectral"`: Bowen–York data solved once and evaluated on every level agree with the
    /// finite-difference solve on each box to that solver's error, and stay finite everywhere.
    #[test]
    fn spectral_puncture_data_on_every_level() {
        let text = |solver: &str| {
            format!("format = 2\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n{solver}\n[[initial_data.puncture]]\nmass = 0.5\nposition = [1.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-0.95, 0.05, 0.05]\nmomentum = [0.0, -0.1, 0.0]\nspin = [0.0, 0.0, 0.05]\n[evolution]\nt_end = 1.0\n")
        };
        let fd = build(&crate::runfile::parse(&text("")).unwrap()).unwrap();
        let sp = build(&crate::runfile::parse(&text("solver = \"spectral\"\nn_a = 24\nn_b = 24\nn_phi = 8")).unwrap()).unwrap();
        let st = fd.levels[0][0].grid.raw().len() / 25usize.pow(3);
        for (l, (a, b)) in fd.levels.iter().zip(&sp.levels).enumerate() {
            let (ra, rb) = (a[0].grid.raw(), b[0].grid.raw());
            assert!(rb.iter().all(|v| v.is_finite()));
            let d = ra.chunks(st).zip(rb.chunks(st)).map(|(x, y)| (x[crate::z4c::Z_CHI] - y[crate::z4c::Z_CHI]).abs()).fold(0.0, f64::max);
            println!("level {l}: max |χ_FD − χ_spectral| = {d:.2e}");
            assert!(d > 0.0 && d < 5e-3, "level {l}: {d:e}");
        }
    }

    /// `kind = "xcts"` with black holes on refined levels: with K = 0 and no matter the conformal factor is
    /// the Bowen–York puncture solution, so χ and the extrinsic curvature on every level equal those of
    /// `kind = "punctures"` up to the far-field boundary sums of the coarsest level (the XCTS solve sums the
    /// sources' moments over the unknowns only); the lapse is the XCTS one (positive, below one), the shift
    /// Ω × r; with `initial_gauge = "standard"` the gauge is the usual one. `roemer check` describes the data.
    #[test]
    fn xcts_black_holes_on_every_level() {
        use crate::z4c::{Z_ALPHA, Z_AT, Z_BETA, Z_CHI};
        let body = "[[initial_data.black_hole]]\nmass = 0.5\nposition = [1.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.black_hole]]\nmass = 0.5\nposition = [-0.95, 0.05, 0.05]\nmomentum = [0.0, -0.1, 0.0]\nspin = [0.0, 0.0, 0.05]\n[evolution]\nt_end = 1.0\n";
        let text = |kind: &str, extra: &str| format!("format = 2\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"{kind}\"\n{extra}\n{}", body.replace("black_hole", if kind == "xcts" { "black_hole" } else { "puncture" }));
        let rf = crate::runfile::parse(&text("xcts", "omega = [0.0, 0.0, 0.02]")).unwrap();
        assert!(describe(&rf).contains("extended conformal thin sandwich") && describe(&rf).contains("2 black hole(s)"), "{}", describe(&rf));
        assert_eq!(rf.initial_data.puncture_positions().len(), 2);
        let xc = build(&rf).unwrap();
        let by = build(&crate::runfile::parse(&text("punctures", "")).unwrap()).unwrap();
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
                    let (gx, gy) = (a[0].origin[0] + crate::boundary::coord(p / (n * n), n, h), a[0].origin[1] + crate::boundary::coord((p / n) % n, n, h));
                    (x[Z_BETA] + 0.02 * gy).abs().max((x[Z_BETA + 1] - 0.02 * gx).abs()).max(x[Z_BETA + 2].abs())
                })
                .fold(0.0, f64::max);
            println!("XCTS level {l}: |χ − χ_BY| {dchi:.1e}, |Ã − Ã_BY| {dat:.1e}, α in [{amin:.3}, {amax:.3}], |β − Ω×r| {dshift:.1e}");
            assert!(dchi < 2e-4 && dat < 1e-4, "level {l}: {dchi:e} {dat:e}");
            assert!(amin > 0.0 && amax < 1.0 && dshift < 1e-12, "level {l}: α {amin} … {amax}, shift {dshift:e}");
        }
        // the standard gauge: pre-collapsed lapse, zero shift
        let std = build(&crate::runfile::parse(&text("xcts", "initial_gauge = \"standard\"").replace("[evolution]", "[gauge]\ninitial_lapse = \"pre-collapsed\"\n[evolution]")).unwrap()).unwrap();
        let r = std.levels[1][0].grid.raw();
        assert!(r.chunks(st).all(|x| (x[Z_ALPHA] - x[Z_CHI].sqrt()).abs() < 1e-14 && x[Z_BETA..Z_BETA + 3].iter().all(|b| *b == 0.0)));
        // errors
        let bad = |from: &str, to: &str| crate::runfile::parse(&text("xcts", "").replacen(from, to, 1)).unwrap_err();
        assert!(bad("kind = \"xcts\"", "kind = \"xcts\"\nlapse_at_puncture = 2.0").contains("lapse_at_puncture"));
        assert!(bad("kind = \"xcts\"", "kind = \"xcts\"\ninitial_gauge = \"zero\"").contains("initial_gauge"));
        assert!(bad("kind = \"xcts\"", "kind = \"xcts\"\n[initial_data.star]\nrho_c = 1e-3").contains("together"));
        assert!(bad("mass = 0.5", "mass = 0.0").contains("[initial_data.black_hole 1] mass"));
        assert!(crate::runfile::parse(&text("xcts", "").replace("[[initial_data.black_hole]]", "[[initial_data.hole]]")).unwrap_err().contains("unknown key 'hole'"));
    }

    /// `kind = "xcts"` with a star: the spacetime solved with the TOV star as matter equals the TOV solution
    /// to truncation error, and the star evolves like the `tov` one.
    #[test]
    fn a_star_from_xcts() {
        let xcts = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[initial_data.star]\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\nr_out = 6.0\n";
        let tov = xcts.replace("kind = \"xcts\"\n[initial_data.star]", "kind = \"tov\"");
        let (rx, rt) = (crate::runfile::parse(xcts).unwrap(), crate::runfile::parse(&tov).unwrap());
        assert!(rx.initial_data.is_star() && describe(&rx).contains("TOV star"));
        let (bx, bt) = (build(&rx).unwrap(), build(&rt).unwrap());
        let st = bx.levels[0][0].grid.raw().len() / 41usize.pow(3);
        let (ax, at) = (bx.levels[0][0].grid.raw(), bt.levels[0][0].grid.raw());
        let d = |f: usize| ax.chunks(st).zip(at.chunks(st)).map(|(x, y)| (x[f] - y[f]).abs()).fold(0.0, f64::max);
        let (dchi, dalpha) = (d(crate::z4c::Z_CHI), d(crate::z4c::Z_ALPHA));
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
        assert!(crate::runfile::parse(&xcts.replace("t_end = 1.0", "t_end = 1.0\ncowling = true")).is_ok());
        assert!(crate::runfile::parse(&xcts.replace("points = 41", "points = 41\nlevels = 2")).unwrap_err().contains("one level"));
    }
}

const CK_FLUID_MAGIC: &[u8; 8] = b"NRCKFL01";

/// The fluid branch of [`run_with`] (0.3 item 4): a polytropic TOV star on one level, the fluid
/// coupled to Z4c, or on the fixed spacetime with `[evolution] cowling = true`. Observers:
/// `constraints`, `adm` and `fluid` (t, ρ_c, ρ_max, rest mass, α_c). Checkpoints hold the grid, the
/// fluid's conserved and primitive variables (the primitives seed the next recovery, so a resumed
/// run equals an uninterrupted one bit for bit) and the output so far.
fn run_fluid(rf: &RunFile, name: &str, out_dir: &Path, attrs: &[(&str, &str)], opts: &RunOptions, mut log: impl FnMut(&str)) -> Result<(), String> {
    use crate::fluid3d::{Fluid3d, FluidZ4c, Tov};
    let (k, rho_c, rho_atm, pressure_factor, velocity, xcts) = match &rf.initial_data {
        InitialDataSpec::Tov { k, rho_c, rho_atm, pressure_factor, velocity, .. } => (*k, *rho_c, *rho_atm, *pressure_factor, *velocity, None),
        InitialDataSpec::Xcts(x) => {
            let st = x.star.as_ref().expect("a star");
            (st.k, st.rho_c, st.rho_atm, 1.0, 0.0, Some(x))
        }
        // imported data (roadmap 5g): the data set's two stars replace the TOV star below (K and ρ_c set from the
        // data set once it is read: the TOV star of the same polytrope and the largest density, unused)
        InitialDataSpec::Lorene(spec) => (0.0, 0.0, spec.rho_atm, 1.0, 0.0, None),
        _ => unreachable!(),
    };
    let lorene = match &rf.initial_data {
        InitialDataSpec::Lorene(spec) => Some((spec, crate::lorene::LoreneData::read(Path::new(&spec.file))?)),
        _ => None,
    };
    // the equation of state: the run file's, or for imported data the data set's polytrope (a Γ-law gas)
    let (eos, k, rho_c) = match &lorene {
        Some((_, d)) => (d.eos()?, d.info.k, d.rho_max()),
        None => (rf.initial_data.fluid_eos().expect("a star"), k, rho_c),
    };
    for o in &rf.observe {
        if !["constraints", "adm", "fluid", "horizon", "fields", "tracers"].contains(&o.kind.as_str()) {
            return Err(format!("observer '{}' is not available for a star (constraints, adm, fluid, horizon, fields, tracers)", o.kind));
        }
    }
    validate(rf)?;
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
    std::fs::create_dir_all(out_dir).map_err(|e| format!("{}: {e}", out_dir.display()))?;
    let path = out_dir.join(format!("{name}.h5"));
    let ck_dir = out_dir.join("checkpoints");
    std::fs::create_dir_all(&ck_dir).map_err(|e| format!("{}: {e}", ck_dir.display()))?;
    let ck_path = ck_dir.join(format!("{name}.ckpt"));
    let identity = checkpoint_identities(rf);
    let mut grid = Z4cGrid::new(g.points, g.spacing, crate::z4c_grid::Z4cBoundary::Sommerfeld);
    grid.set_radpower(Some(1.0));
    match xcts {
        None if lorene.is_some() => {
            let (spec, d) = lorene.as_ref().unwrap();
            let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
            fill_lorene(&mut grid, [0.0; 3], d, spec, lapse)?;
        }
        None => grid.fill_from_adm(|x| tov.at(x).0),
        Some(spec) => {
            let sol = solve_xcts_star(spec, &tov, g.points, g.spacing)?;
            let lapse = if rf.gauge.pre_collapsed_lapse { InitialLapse::PreCollapsed } else { InitialLapse::One };
            grid.fill_from_adm(sol.adm(xcts_gauge(spec, lapse)));
        }
    }
    // a pressure factor other than 1 perturbs the star (the metric stays that of the equilibrium); exactly 1
    // leaves the data untouched
    let fluid = Fluid3d::with_atmosphere(eos, &grid, rho_atm, rf.evolution.atmosphere, |x| {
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
    let excision_lapse = rf.evolution.fluid_excision_lapse.unwrap_or(crate::fluid3d::DEFAULT_EXCISION_LAPSE);
    fz.fluid.excision_lapse = excision_lapse;
    fz.fluid.scheme = rf.evolution.fluid_scheme;
    let c = (g.points - 1) / 2;
    let mut out = RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    let star_note = match &lorene {
        Some((_, d)) => {
            // the imported stars on the grid against the data set's own masses (roadmap 5g)
            let (m_b, r_m) = (fz.fluid.rest_mass(), 0.9 * half);
            let m_adm = crate::lorene::adm_mass_conformally_flat(&fz.grid, r_m, 24);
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
    out.set_attr(
        "star",
        &star_note.unwrap_or_else(|| format!(
            "TOV {}, rho_c = {rho_c}: M = {:.6}, R = {:.4} (areal), {}{}",
            tov.describe_eos(),
            tov.mass,
            tov.radius,
            if rf.evolution.cowling { "Cowling" } else { "coupled to Z4c" },
            if xcts.is_some() { ", spacetime from an XCTS solve" } else { "" }
        )),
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
        .map(|(o, n)| (o.kind == "fields").then(|| crate::fields_output::FieldsObserver::new(o, n, name, out_dir, 1, true, [0.0; 3])).transpose())
        .collect::<Result<_, _>>()?;
    for f in fobs.iter().flatten() {
        f.declare(&mut out);
    }
    // tracers (roadmap 5l): their series are declared when they are placed, at the first step
    let mut tobs = crate::tracers::observers(&rf.observe, &names, rf.evolution.courant * g.spacing)?;
    for (o, n) in rf.observe.iter().zip(&names) {
        if o.kind == "fields" || o.kind == "tracers" {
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
    let dt = rf.evolution.courant * g.spacing;
    let steps = (rf.evolution.t_end / dt).round() as usize;
    let mut next: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut star_horizon_r: Vec<f64> = vec![0.0; rf.observe.len()];
    let mut first = 0usize;
    if let Ok(bytes) = std::fs::read(&ck_path) {
        let mut cr = CkRead(&bytes, 0);
        if cr.take(8)? != CK_FLUID_MAGIC {
            return Err(format!("{}: not a fluid checkpoint", ck_path.display()));
        }
        if !same_run(&cr.bytes()?, &identity) {
            return Err(format!("{}: written by a different run file; remove it to start again", ck_path.display()));
        }
        first = cr.u64()? as usize;
        let raw = cr.f64s()?;
        if raw.len() != fz.grid.raw().len() {
            return Err("checkpoint: grid sizes differ".into());
        }
        fz.grid.raw_mut().copy_from_slice(&raw);
        let u = cr.f64s()?;
        let q = cr.f64s()?;
        fz.fluid.u = u.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect();
        fz.fluid.q = q.chunks(5).map(|v| [v[0], v[1], v[2], v[3], v[4]]).collect();
        next = cr.f64s()?;
        out = RunOutput::from_bytes(cr.bytes()?)?;
        note_resume(&mut out, attrs, first as f64 * dt);
        // the horizon searches' last radii (added in 0.5; older checkpoints end before them)
        if cr.1 < cr.0.len() {
            star_horizon_r = cr.f64s()?;
        }
        for tb in tobs.iter_mut().flatten() {
            tb.restore(&cr.f64s()?)?;
        }
        log(&format!("{name}: resuming at step {first} (t = {})", first as f64 * dt));
    }
    // on the GPU, the processor objects are brought up to date only when an observer or a checkpoint
    // needs them (or at the end); the steps are the same, so the output is the same bit for bit
    let mut gpu = match rf.evolution.device.as_str() {
        "gpu" => {
            let make = opts.star_gpu.ok_or("[evolution] device = \"gpu\": this program has no GPU stepper (use roemer)")?;
            log(&format!("{name}: evolving the star on the GPU"));
            Some(make(&fz, rf.evolution.cowling)?)
        }
        _ => None,
    };
    // the excised region: inside the largest of the horizons last found (restored on a resume); none when the
    // excision is turned off
    let horizon_radius = |r: &[f64]| if excision_lapse > 0.0 { r.iter().fold(0.0f64, |m, &x| m.max(x)) } else { 0.0 };
    fz.fluid.excision_radius = horizon_radius(&star_horizon_r);
    if let Some(g) = gpu.as_mut() {
        g.set_excision_radius(fz.fluid.excision_radius);
    }
    let start = std::time::Instant::now();
    let (mut last_write, mut last_ck) = (std::time::Instant::now(), std::time::Instant::now());
    for s in first..=steps {
        let t = s as f64 * dt;
        let stop_now = opts.stop_after_steps.is_some_and(|k| s == k && s > first);
        let ck_due = s > first && (stop_now || last_ck.elapsed().as_secs_f64() > 60.0 * opts.checkpoint_minutes);
        let mut fresh = true;
        if let Some(g) = gpu.as_mut() {
            // tracers read the state at every one of their steps (copied back here as for any observer, so that
            // their histories equal the processor run's bit for bit)
            let obs_due = rf.observe.iter().enumerate().any(|(i, _)| t + 1e-9 >= next[i]) || tobs.iter().flatten().any(|tb| tb.is_step(s));
            fresh = s == first || ck_due || obs_due || s == steps;
            if fresh && s > first {
                g.download_into(&mut fz)?;
            }
        }
        // a state that is not finite is never written: the last good checkpoint stays (the check below then
        // stops the run)
        let ck_due = ck_due && {
            let ok = fz.grid.raw().iter().all(|v| v.is_finite()) && fz.fluid.u.iter().chain(&fz.fluid.q).flatten().all(|v| v.is_finite());
            if !ok {
                log(&format!("{name}: t = {t}: the state is not finite: no checkpoint written (the last one is kept)"));
            }
            ok
        };
        if ck_due {
            let mut ck = Ck(CK_FLUID_MAGIC.to_vec());
            ck.bytes(identity[0].as_bytes());
            ck.u64(s as u64);
            ck.f64s(fz.grid.raw());
            ck.f64s(&fz.fluid.u.iter().flatten().copied().collect::<Vec<_>>());
            ck.f64s(&fz.fluid.q.iter().flatten().copied().collect::<Vec<_>>());
            ck.f64s(&next);
            ck.bytes(&out.to_bytes()?);
            ck.f64s(&star_horizon_r);
            for tb in tobs.iter().flatten() {
                ck.f64s(&tb.to_f64s());
            }
            write_checkpoint(&ck_path, &ck.0)?;
            out.write(&path)?;
            last_ck = std::time::Instant::now();
            if stop_now {
                log(&format!("== {name}: stopped at step {s} with a checkpoint"));
                return Ok(());
            }
        }
        for (i, o) in rf.observe.iter().enumerate() {
            if let Some(tb) = tobs[i].as_mut() {
                let field = crate::tracers::PointFluid { grid: &fz.grid, fluid: &fz.fluid };
                tb.at_step(&field, s, t, &mut next[i], o.every, &mut out)?;
                continue;
            }
            if t + 1e-9 < next[i] {
                continue;
            }
            next[i] += o.every;
            let hw = half;
            let row: Vec<f64> = match o.kind.as_str() {
                "constraints" => {
                    // with the fluid's E = (τ + D)/√γ and S_i/√γ as the source (the vacuum constraints would
                    // report the matter itself inside the star)
                    let (n, u) = (fz.grid.n(), &fz.fluid.u);
                    let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                        let w = u[(ix * n + iy) * n + iz];
                        ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                    };
                    let cs = fz.grid.constraints_in_shell_with([0.0; 3], key_f64(o, "r_in", 0.0), key_f64(o, "r_out", 0.8 * hw), Some(&src));
                    vec![t, cs.hamiltonian_rms, cs.momentum_rms]
                }
                "adm" => {
                    let (rad, nt) = (key_f64(o, "radius", 0.8 * hw), key_usize(o, "n_theta", 16));
                    vec![t, fz.grid.adm_mass(rad, nt), fz.grid.adm_angular_momentum_z(rad, nt)]
                }
                "fields" => {
                    // the fluid's E = (τ + D)/√γ and S_i/√γ as the constraints' source, as for `constraints`
                    let (n, u) = (fz.grid.n(), &fz.fluid.u);
                    let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                        let w = u[(ix * n + iy) * n + iz];
                        ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
                    };
                    let view = crate::fields_output::BoxView { level: 0, index: 0, grid: &fz.grid, origin: [0.0; 3], fluid: Some(&fz.fluid.q), source: Some(&src) };
                    fobs[i].as_ref().unwrap().observe(&mut out, t, &[view])?;
                    continue;
                }
                "horizon" => {
                    // an apparent horizon about the centre (a collapse): searched from the last one found, else
                    // from r0; with the rest mass outside the mean radius
                    let hs = HorizonSettings { l_max: key_usize(o, "l_max", 4), n_theta: 2 * key_usize(o, "l_max", 4) + 2, tol: 1e-7, ..Default::default() };
                    let r0 = if star_horizon_r[i] > 0.0 { star_horizon_r[i] } else { key_f64(o, "r0", 1.0) };
                    match find_horizon(&fz.grid, [0.0; 3], r0, &hs) {
                        Some(h) => {
                            star_horizon_r[i] = h.mean_radius;
                            vec![t, h.irreducible_mass, h.mean_radius, h.max_expansion, fz.fluid.rest_mass_outside(h.mean_radius)]
                        }
                        None => vec![t, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
                    }
                }
                _ => {
                    let rho_max = fz.fluid.q.iter().fold(0.0f64, |m, q| m.max(q[0]));
                    vec![t, fz.fluid.central_density(), rho_max, fz.fluid.rest_mass(), fz.grid.get(c, c, c, crate::z4c::Z_ALPHA)]
                }
            };
            out.push(&names[i], &row);
        }
        // a horizon found (or grown) moves the edge of the excised region
        let r_exc = horizon_radius(&star_horizon_r);
        if r_exc != fz.fluid.excision_radius {
            fz.fluid.excision_radius = r_exc;
            if let Some(g) = gpu.as_mut() {
                g.set_excision_radius(r_exc);
            }
        }
        if s % 10 == 0 {
            log(&format!("{name}: t = {t:.3} / {} ({:.0} s)", rf.evolution.t_end, start.elapsed().as_secs_f64()));
        }
        let finite = !fresh || fz.grid.raw().iter().all(|v| v.is_finite()) && fz.fluid.u.iter().flatten().all(|v| v.is_finite());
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
                None if rf.evolution.cowling => fz.fluid.step(dt),
                None => fz.step(dt),
            };
            if let Err(e) = r {
                out.set_attr("result", &format!("failed at t = {t}: {e}"));
                out.write(&path)?;
                return Err(format!("t = {t}: {e}"));
            }
            // the first step in which the excision acted: logged once, and kept as an attribute (which also
            // travels in the checkpoint, so a resumed run does not report it again)
            if out.attr("fluid_excision").is_none() && gpu.as_ref().map_or(fz.fluid.excised, |g| g.excised()) {
                let note = format!("fluid held at the atmosphere where α < {excision_lapse} inside the apparent horizon (r < {:.3}; there also where its recovery fails), from t = {t}", fz.fluid.excision_radius);
                log(&format!("{name}: {note}"));
                out.set_attr("fluid_excision", &note);
            }
        }
    }
    out.set_attr("result", &format!("completed to t = {}", rf.evolution.t_end));
    out.write(&path)?;
    remove_checkpoints(&ck_path);
    log(&format!("== {name}: completed in {:.0} s, {}", start.elapsed().as_secs_f64(), path.display()));
    Ok(())
}
