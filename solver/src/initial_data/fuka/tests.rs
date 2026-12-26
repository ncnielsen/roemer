//! The FUKA import's tests (ported from `feat/fuka-import` at 9d1102d onto the run loop and the registry, 0.10
//! step 2). The branch tested with a synthetic stellarcollapse table; the tabulated EOS is ported separately, so
//! these tests use the piecewise polytrope (SLy with a thermal part, FUKA's `Cold_PWPoly`) and the Γ-law. The
//! runs' digests were recorded at the branch tip with the same run files (test rule 9 of the step-1 design) and are
//! checked here: [`TIP_DIGESTS`]. The branch's own table run gave `8cdee8bd2050471a` (series fluid, track,
//! constraints of `a_fuka_run_equals_superposed_table_stars`); with the tabulated EOS ported (0.10 step 2) its three
//! table tests are restored at the end of this file, and that run gives the same digest. The run files' defaults
//! that changed since the branch tip (0.10: `failed_recovery = "keep_density"`, `[fluid] prolongation = "mc"`) are
//! pinned to the tip's in the runs compared with its digests ([`tip_numerics`]).

use super::*;
use crate::hydro::fluid3d::Tov;
use crate::hydro::fluid_tree::stars::MovingStar;
use crate::initial_data::lorene::{points_of, write_points_in};
use crate::run::runfile::InitialDataSpec;

/// The digests of the series of the runs of [`branch_tip_digests`] at the branch tip (9d1102d, through the 0.9 run
/// loops): FNV-1a over each series' name, columns and every value's bits ([`series_digest`]).
/// Recorded again on 26 December 2026, when Γ̃ⁱ of new initial data became right on the outer two layers of a box: with
/// the old start the runs still gave the branch tip's digests; the repair moved the stars by at most 5e-8 and changed the
/// largest density by at most 2e-10 of its value.
const TIP_DIGESTS: [(&str, &str); 3] = [("gamma_chains", "10039ef21ab8e39b"), ("gamma_one_level", "34eb840b1e8e25e5"), ("sly_chains", "4e5d343cb653606c")];

/// A fresh scratch directory: emptied first, since the runs resume a checkpoint they find in their output directory
/// (one left by an earlier test process of the same process id, whose run was started with other defaults, would be
/// continued with them: `run::resume::as_started`).
fn scratch(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("nr-fuka-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// SLy with Γ_th = 1.8 (FUKA's `Cold_PWPoly` with a thermal part in the evolution).
fn sly() -> Eos {
    Eos::Hybrid(crate::hydro::eos::Hybrid { cold: crate::hydro::eos::PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.8 })
}

/// The Γ = 2 Γ-law.
fn gamma2() -> Eos {
    Eos::GammaLaw(crate::hydro::eos::GammaLaw { gamma: 2.0 })
}

/// Two stars of `eos` (K for the Γ-law), ρ_c = 1.28e-3, at x = ∓9 moving with v_y = ±0.3 (as LORENE's follow test).
fn two_stars(eos: &Eos, k: f64) -> [MovingStar; 2] {
    let tov = || Tov::solve_eos(eos, k, 1.28e-3);
    [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }]
}

const GRID: &str = "format = 2\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\nchains_from = 1\nchain_points = 21\n";
const GRID1: &str = "format = 2\n[grid]\nspacing = 1.0\npoints = 41\n";
const REST: &str = "[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"track\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n";
const REST1: &str = "[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n";
const SLY: &str = "[fluid]\neos = \"sly\"\ngamma_th = 1.8\n";

/// A `kind = "fuka"` run file: `grid`, the values file, `id` more `[initial_data]` keys, `fluid` (a `[fluid]` table
/// or nothing) and `rest`.
fn fuka_file(grid: &str, values: &Path, id: &str, fluid: &str, rest: &str) -> String {
    format!(
        "{grid}[initial_data]\nkind = \"fuka\"\nfile = \"{}\"\n{id}[[initial_data.star_centre]]\nposition = [-9.0, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [9.0, 0.0, 0.0]\n{fluid}{rest}",
        values.display()
    )
}

/// Write synthetic FUKA values of `stars` (EOS `eos`, FUKA's type `eos_type`) at the points of `rf`.
fn write_values(rf: &crate::run::runfile::RunFile, dir: &Path, values: &Path, stars: &[MovingStar], eos: &Eos, eos_type: &str) -> RawFuka {
    let pp = dir.join("bns.points");
    write_points_in(&pp, &points_of(rf).unwrap(), km_per_unit()).unwrap();
    let raw = RawFuka::synthetic_binary(&pp, stars, eos, eos_type).unwrap();
    raw.write(values).unwrap();
    raw
}

/// FNV-1a 64 over the named series: name, columns, every value's bits.
fn series_digest(out: &crate::run::output::RunOutput, names: &[&str]) -> String {
    let mut h: u64 = 0xcbf29ce484222325;
    let mut eat = |b: &[u8]| {
        for x in b {
            h ^= *x as u64;
            h = h.wrapping_mul(0x100000001b3);
        }
    };
    for n in names {
        let s = out.series(n).unwrap();
        eat(n.as_bytes());
        for c in &s.columns {
            eat(c.as_bytes());
        }
        for r in &s.rows {
            // (where each star has its own box the shell now lies about the first; the branch tip's lay about the
            // grid's centre, held no point and gave H = M = 0)
            let about_a_star = *n == "constraints" && names.contains(&"track");
            assert!(r.iter().all(|v| v.is_finite()) && (!about_a_star || (r[1] > 0.0 && r[2] > 0.0)), "{n}: {r:?}");
            for v in if about_a_star { vec![r[0], 0.0, 0.0] } else { r.clone() } {
                eat(&v.to_bits().to_le_bytes());
            }
        }
    }
    format!("{h:016x}")
}

/// The values format and its conversion: a synthetic binary written in FUKA's units (Cactus constants) and
/// conventions, read back in the software's (IAU G M_sun): every field to round-off, the header's centres, radii
/// and masses; the comparison with the evolution's EOS (SLy) finds the data on its cold part; a pressure 3 % off,
/// values of the other exporter and points of LORENE's unit are refused.
#[test]
fn reads_a_synthetic_fuka_binary() {
    let dir = scratch("read");
    let values = dir.join("bns.values");
    let rf = crate::run::runfile::parse(&fuka_file(GRID, &values, "", SLY, REST)).unwrap();
    let spec = rf.initial_data.imported().unwrap();
    assert_eq!(spec.kind(), "fuka");
    let eos = spec.fuka.as_ref().unwrap().eos.as_ref().unwrap().build().unwrap();
    assert_eq!(eos, sly());
    let stars = two_stars(&eos, 0.0);
    let pts = points_of(&rf).unwrap();
    let raw = write_values(&rf, &dir, &values, &stars, &eos, "Cold_PWPoly");
    let pp = dir.join("bns.points");
    assert!(is_fuka_values(&values) && !is_fuka_values(&pp));
    let back = RawFuka::read(&values).unwrap();
    assert!(back.arrays.iter().flatten().zip(raw.arrays.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()) && back.scalars.map(f64::to_bits) == raw.scalars.map(f64::to_bits) && back.eos_type == raw.eos_type);
    let d = LoreneData::read(&values).unwrap();
    let f = d.info.fuka.as_ref().unwrap();
    // FUKA's units against the software's: 7e-5 in length, 3e-4 in density
    println!("FUKA's units over the software's: length {:.8}, density {:.8}, mass {:.8}", f.unit_ratios[0], f.unit_ratios[1], f.unit_ratios[2]);
    assert!((f.unit_ratios[0] - 1.0).abs() < 1e-4 && (f.unit_ratios[1] - 1.0).abs() < 1e-3 && f.unit_ratios[0] != 1.0);
    assert!(!f.has_ye && f.t_beta.is_nan());
    let c = d.info.centres.unwrap();
    assert!((c[0][0] + 9.0).abs() < 1e-12 && (c[1][0] - 9.0).abs() < 1e-12 && (d.info.separation - 18.0).abs() < 1e-12);
    assert!((d.info.radii[1][2] - stars[1].tov.radius_isotropic).abs() < 1e-12);
    assert!((d.info.baryon_masses[0] / stars[0].tov.rest_mass - 1.0).abs() < 1e-12);
    assert!((d.info.adm_mass / (2.0 * stars[0].tov.mass) - 1.0).abs() < 1e-12);
    assert_eq!(d.len(), pts.len());
    for &x in pts.iter().step_by(31) {
        let s = d.sample(x).unwrap();
        let ((g, k, alpha, beta), q) = crate::hydro::fluid_tree::stars::superposed(&stars, x);
        // (the points go through km and back, and the boosted stars' K_ij are sensitive to that: 10⁻¹³ absolute)
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs() + 1e-12;
        assert!(close(s.alpha, alpha) && (0..6).all(|i| close(s.g[i], g[i]) && close(s.k[i], k[i])) && (0..3).all(|i| close(s.beta[i], beta[i]) && close(s.v[i], q[1 + i])), "{x:?}: {s:?} vs {g:?} {k:?} {alpha} {beta:?} {q:?}");
        // (ρ and p through FUKA's density unit and back: 10⁻¹³ relative, a little more far out in the stars' tails)
        let strict = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs();
        assert!(strict(s.rho, q[0]) && strict(s.p, q[4]), "{x:?}: {} {} / {} {}", s.rho, q[0], s.p, q[4]);
        assert!(s.ye.is_nan());
    }
    // the evolution's EOS: the data lie on its cold part
    let (dp, de, dy) = eos_mismatch(&d, &eos);
    println!("synthetic FUKA data against SLy: |dp/p| {dp:.2e}, |d eps| {de:.2e}, |d Ye| {dy:.2e}");
    assert!(dp < 1e-10 && de < 1e-12 && dy == 0.0);
    let (d2, eos2) = LoreneData::load(&spec).unwrap();
    assert_eq!(eos2, sly());
    let desc = d2.describe();
    assert!(desc.contains("FUKA binary neutron star") && desc.contains("Cold_PWPoly") && !desc.contains("T_beta") && !desc.contains("of Ye"), "{desc}");
    // a pressure 3 % above SLy's: refused, accepted with a larger tolerance
    let mut off = raw.clone();
    for p in off.arrays[21].iter_mut() {
        *p *= 1.03;
    }
    off.write(&values).unwrap();
    let e = LoreneData::load(&spec).unwrap_err();
    assert!(e.contains("not the same equation of state"), "{e}");
    // an ε far off: said in the check that the run's log and output hold, not refused (the fluid starts on the EOS)
    let mut eps = raw.clone();
    for e in eps.arrays[20].iter_mut() {
        *e += 0.05;
    }
    eps.write(&values).unwrap();
    let said = LoreneData::load(&spec).unwrap().0.info.fuka.unwrap().eos_check;
    assert!(said.contains("warning: beyond eos_tolerance = 0.01: epsilon by 5.00e-2"), "{said}");
    assert!(!d2.info.fuka.as_ref().unwrap().eos_check.contains("warning"));
    // a comparison that gives no number is no agreement (the largest difference passed over it)
    let mut nan = LoreneData::read(&values).unwrap();
    let k = (0..nan.samples.len()).max_by(|&a, &b| nan.samples[a].rho.total_cmp(&nan.samples[b].rho)).unwrap();
    nan.samples[k].p = f64::NAN;
    assert!(eos_mismatch(&nan, &eos).0.is_nan());
    let loose = crate::run::runfile::parse(&fuka_file(GRID, &values, "eos_tolerance = 0.05\n", SLY, REST)).unwrap().initial_data.imported().unwrap();
    let (d3, _) = LoreneData::load(&loose).unwrap();
    // the pressures the fluid starts with are the EOS's, not the data's
    let x = [-9.0, 0.0, 0.0];
    let Eos::Hybrid(h) = sly() else { unreachable!() };
    assert_eq!(d3.primitive(x)[4], h.cold.cold(d3.sample(x).unwrap().rho).0);
    // points of LORENE's unit of length; values of lorene-export with kind = "fuka" and the reverse
    let mut lorene_units = raw.clone();
    lorene_units.km_per_unit = crate::initial_data::lorene::units::length_km();
    lorene_units.write(&values).unwrap();
    assert!(LoreneData::read(&values).unwrap_err().contains("fuka-points"));
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    crate::initial_data::lorene::RawValues::synthetic_tov(&pp, &tov).unwrap().write(&values).unwrap();
    assert!(LoreneData::load(&spec).unwrap_err().contains("use kind = \"lorene\""));
    raw.write(&values).unwrap();
    let lorene = crate::run::runfile::parse(&format!("{GRID}[initial_data]\nkind = \"lorene\"\nfile = \"{}\"\n[[initial_data.star_centre]]\nposition = [-9.0, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [9.0, 0.0, 0.0]\n{REST}", values.display())).unwrap();
    let InitialDataSpec::Lorene(lspec) = &lorene.initial_data else { panic!() };
    assert!(LoreneData::load(lspec).unwrap_err().contains("use kind = \"fuka\""));
    std::fs::remove_dir_all(&dir).ok();
}

/// The evolution's origin (FUKA 3.0: the centre of mass; the exporter's point (x, y, z) is Kadath's
/// (x − com, y + comy, z), 2.x's (x − com, y − comy, z)). A synthetic binary whose stars lie at y = −0.7 with
/// comy = 0.7 and com = 0.4 (FUKA's stars on Kadath's x axis) is read as FUKA 3.0.0 data, its centres in the
/// points' frame, so the run file's centres are the exporter's and the stars are found there; the same header
/// stated as 2.x (the other sign) is refused, and a file of format `NRFVAL01` (no version: the 2.x exporter)
/// whose centres follow 2.x's convention (y = +comy) is read.
#[test]
fn fuka_origin_follows_the_exporter_version() {
    let dir = scratch("origin");
    let values = dir.join("bns.values");
    let (y, com, comy) = (-0.7, 0.4, 0.7);
    let file = |y: f64| {
        format!(
            "{GRID}[initial_data]\nkind = \"fuka\"\nfile = \"{}\"\n[[initial_data.star_centre]]\nposition = [-9.0, {y}, 0.0]\n[[initial_data.star_centre]]\nposition = [9.0, {y}, 0.0]\n{SLY}{REST}",
            values.display()
        )
    };
    let rf = crate::run::runfile::parse(&file(y)).unwrap();
    let spec = rf.initial_data.imported().unwrap();
    let eos = sly();
    let mut stars = two_stars(&eos, 0.0);
    stars[0].position[1] = y;
    stars[1].position[1] = y;
    let mut raw = write_values(&rf, &dir, &values, &stars, &eos, "Cold_PWPoly");
    let lam = FUKA_LENGTH_CM / (km_per_unit() * 1e5);
    // the synthetic header: FUKA 3.0.0, comy = −y; then com as well (the exporter's centres: Kadath's x + com)
    assert_eq!(raw.scalars[26], 30000.0);
    assert!((raw.scalars[3] - (-y / lam)).abs() < 1e-15);
    raw.scalars[2] = com / lam;
    raw.scalars[3] = comy / lam;
    raw.write(&values).unwrap();
    assert_eq!(RawFuka::read(&values).unwrap().scalars.map(f64::to_bits), raw.scalars.map(f64::to_bits));
    let (d, _) = LoreneData::load(&spec).unwrap();
    let f = d.info.fuka.as_ref().unwrap();
    assert!(origin_at_centre_of_mass(f.version) && version_text(f.version) == "3.0.0");
    let c = d.info.centres.unwrap();
    for (k, x) in [(0, -9.0), (1, 9.0)] {
        assert!((c[k][0] - x).abs() < 1e-12 && (c[k][1] - y).abs() < 1e-12 && c[k][2] == 0.0, "{c:?}");
        // in Kadath's frame: on the x axis, com to the left of the points' frame
        let q = kadath_point(c[k], f.com[0], f.com[1], f.version);
        assert!((q[0] - (x - com)).abs() < 1e-12 && q[1].abs() < 1e-12 && q[2] == 0.0, "{q:?}");
    }
    // the centre of mass, the origin, is Kadath's (−com, comy)
    let o = kadath_point([0.0; 3], f.com[0], f.com[1], f.version);
    assert!((o[0] + com).abs() < 1e-12 && (o[1] - comy).abs() < 1e-12);
    let desc = d.describe();
    assert!(desc.contains("FUKA 3.0.0, origin at the centre of mass"), "{desc}");
    // the run file's centres (as fuka-export --centres prints them) are the data set's: the tracked stars
    let tol = 0.5;
    let tracked = d.stars_at(&spec.star_centres, tol).unwrap();
    assert!(tracked.iter().all(|t| t.rho_c > 0.0));
    // the same header stated as FUKA 2.x: its centres are not on Kadath's x axis with 2.x's sign
    let mut v2 = raw.clone();
    v2.scalars[26] = 20000.0;
    v2.write(&values).unwrap();
    let e = LoreneData::load(&spec).unwrap_err();
    assert!(e.contains("not on FUKA's x axis") && e.contains("FUKA 2.x"), "{e}");
    // a file of the 2.x exporter (NRFVAL01, no version) with 2.x's centres (y = +comy): read, as 2.x
    let mut v1 = raw.clone();
    v1.scalars[26] = f64::NAN;
    v1.scalars[3] = -comy / lam;
    v1.write(&values).unwrap();
    assert_eq!(&std::fs::read(&values).unwrap()[..8], b"NRFVAL01");
    let back = RawFuka::read(&values).unwrap();
    assert!(back.scalars[26].is_nan() && back.scalars[..26].iter().zip(&v1.scalars[..26]).all(|(a, b)| a.to_bits() == b.to_bits()));
    let (d1, _) = LoreneData::load(&spec).unwrap();
    let f1 = d1.info.fuka.as_ref().unwrap();
    assert!(!origin_at_centre_of_mass(f1.version) && d1.describe().contains("FUKA 2.x (a values file without the version), origin at Kadath's"));
    std::fs::remove_dir_all(&dir).ok();
}

/// The run file's keys for `kind = "fuka"`: a registry entry with a build function (its table kept, `[fluid] eos`
/// and `gamma_th` copied into it); an equation of state is required (a piecewise polytrope in `[fluid]`, or a Γ-law),
/// `gamma` is refused beside `[fluid] eos`, the tolerance and the gauge are checked, and a LORENE spec prints as
/// before.
#[test]
fn fuka_run_file_keys() {
    let base = "format = 2\n[grid]\nspacing = 1.0\npoints = 41\n[evolution]\nt_end = 1.0\n[initial_data]\nkind = \"fuka\"\nfile = \"x.values\"\n";
    assert!(crate::run::runfile::parse(base).unwrap_err().contains("needs the evolution's equation of state"));
    let rf = crate::run::runfile::parse(&format!("{base}gamma = 2.0\n")).unwrap();
    let InitialDataSpec::Other { kind, table } = &rf.initial_data else { panic!("{:?}", rf.initial_data) };
    assert_eq!(kind, "fuka");
    assert_eq!(table.get("file").and_then(|v| v.as_str()), Some("x.values"));
    let s = rf.initial_data.imported().unwrap();
    assert_eq!(s.fuka, Some(crate::run::runfile::FukaSpec { eos: None, gamma: 2.0, eos_tolerance: 0.01 }));
    assert!(rf.initial_data.is_star() && rf.initial_data.is_fuka() && !crate::run::runner::refined_fluid_run(&rf));
    assert_eq!(crate::run::registry::Registry::system_of(&rf), crate::run::SystemKind::PointStar);
    // the piecewise polytrope of [fluid], kept with the data's table
    let rf = crate::run::runfile::parse(&format!("{base}eos_tolerance = 0.02\ninitial_gauge = \"standard\"\n[fluid]\neos = \"sly\"\ngamma_th = 1.8\n")).unwrap();
    let InitialDataSpec::Other { table, .. } = &rf.initial_data else { panic!() };
    assert!(table.get("eos").and_then(|v| v.as_str()) == Some("sly") && table.get("gamma_th").and_then(|v| v.as_float()) == Some(1.8), "{table:?}");
    let s = rf.initial_data.imported().unwrap();
    let f = s.fuka.as_ref().unwrap();
    assert!(f.eos.as_ref().unwrap().name == "sly" && f.eos.as_ref().unwrap().gamma_th == 1.8 && f.eos_tolerance == 0.02 && !s.gauge_from_data);
    // explicit pieces
    let rf = crate::run::runfile::parse(&format!("{base}[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0]\n")).unwrap();
    assert_eq!(rf.initial_data.imported().unwrap().fuka.unwrap().eos.unwrap().gammas, vec![2.0]);
    assert!(crate::run::runfile::parse(&format!("{base}gamma = 2.0\n[fluid]\neos = \"sly\"\n")).unwrap_err().contains("gamma describes the single polytrope: leave it out"));
    assert!(crate::run::runfile::parse(&format!("{base}eos = \"sly\"\n")).unwrap_err().contains("unknown key 'eos'"));
    assert!(crate::run::runfile::parse(&format!("{base}gamma = 2.0\neos_tolerance = 2.0\n")).unwrap_err().contains("eos_tolerance"));
    assert!(crate::run::runfile::parse(&format!("{base}gamma = 4.0\n")).unwrap_err().contains("gamma = 4.0: use a number > 1 and < 3"));
    assert!(crate::run::runfile::parse(&format!("{base}gamma = 2.0\ninitial_gauge = \"lorene\"\n")).unwrap_err().contains("unknown key 'initial_gauge'"));
    // format 3: [gauge] initial and [fluid.atmosphere] rho_atm go into the kept table under their format-2 names, as
    // the file gives them (so that a format-2 file and its upgrade have the same identity)
    let v3 = base.replace("format = 2", "format = 3");
    let rf = crate::run::runfile::parse(&format!("{v3}gamma = 2.0\n[gauge]\ninitial = \"one\"\n[fluid.atmosphere]\nrho_atm = 1e-11\n")).unwrap();
    let InitialDataSpec::Other { table, .. } = &rf.initial_data else { panic!() };
    assert!(table.get("initial_gauge").and_then(|v| v.as_str()) == Some("standard") && table.get("rho_atm").and_then(|v| v.as_float()) == Some(1e-11), "{table:?}");
    let s = rf.initial_data.imported().unwrap();
    assert!(!s.gauge_from_data && s.rho_atm == 1e-11);
    let rf = crate::run::runfile::parse(&format!("{v3}gamma = 2.0\n")).unwrap();
    let InitialDataSpec::Other { table, .. } = &rf.initial_data else { panic!() };
    assert!(!table.contains_key("initial_gauge") && !table.contains_key("rho_atm") && rf.initial_data.imported().unwrap().gauge_from_data);
    assert!(crate::run::runfile::parse(&format!("{v3}gamma = 2.0\nrho_atm = 1e-11\n")).unwrap_err().contains("format 3 has it as [fluid.atmosphere] rho_atm"));
    assert!(crate::run::runfile::parse(&base.replace("file = \"x.values\"\n", "gamma = 2.0\n")).unwrap_err().contains("file is required"));
    // boxes that follow the stars need their centres
    let e = crate::run::runfile::parse(&format!("{}gamma = 2.0\n", base.replace("points = 41\n", "points = 41\nlevels = 2\nfollow = 1\n"))).unwrap_err();
    assert!(e.contains("fuka-export --centres"), "{e}");
    // two levels: the refined fluid
    let rf = crate::run::runfile::parse(&format!("{}gamma = 2.0\n", base.replace("points = 41\n", "points = 41\nlevels = 2\n"))).unwrap();
    assert!(crate::run::runner::refined_fluid_run(&rf));
    // the registry lists the kind; misspelt, it is suggested
    assert!(crate::run::registry::Registry::builtin().initial_data_kinds().contains(&"fuka"));
    assert!(crate::run::runfile::parse(&base.replace("\"fuka\"", "\"fuk\"")).unwrap_err().contains("did you mean 'fuka'?"));
    // LORENE's spec prints as before
    let l = crate::run::runfile::parse(&base.replace("\"fuka\"", "\"lorene\"")).unwrap();
    assert_eq!(format!("{:?}", l.initial_data), "Lorene(LoreneSpec { file: \"x.values\", rho_atm: 1e-10, gauge_from_data: true, star_centres: [] })");
}

/// The branch tip's numerics where the run files' defaults have changed since: a failed recovery reset to the
/// atmosphere (`failed_recovery = "keep_density"` is the default since 0.10, also with a table) and the minmod
/// prolongation of the refined fluid (`[fluid] prolongation = "mc"` is the default since 0.10). `text` must have
/// `[evolution]` once; a `[fluid]` table, if it has one, takes the prolongation.
fn tip_numerics(text: &str) -> String {
    let atm = "[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n[evolution]\n";
    if text.contains("[fluid]\n") {
        text.replacen("[fluid]\n", "[fluid]\nprolongation = \"minmod\"\n", 1).replacen("[evolution]\n", atm, 1)
    } else {
        text.replacen("[evolution]\n", &format!("[fluid]\nprolongation = \"minmod\"\n{atm}"), 1)
    }
}

/// Test rule 9: the runs of the branch's import with the piecewise polytrope (chains on two levels, tracked) and the
/// Γ-law (chains, and one level on the point-star system), through the run loop, computationally equivalent (identical
/// to the last bit) to the branch tip's ([`TIP_DIGESTS`]).
#[test]
fn branch_tip_digests() {
    let gl = gamma2();
    // (tag, grid, [initial_data] keys, [fluid], EOS, K, series, the rest)
    type Case<'a> = (&'a str, &'a str, &'a str, &'a str, Eos, f64, &'a [&'a str], &'a str);
    let cases: [Case; 3] = [
        ("gamma_chains", GRID, "gamma = 2.0\n", "", gl, 100.0, &["fluid", "track", "constraints"], REST),
        ("gamma_one_level", GRID1, "gamma = 2.0\n", "", gl, 100.0, &["fluid", "constraints"], REST1),
        ("sly_chains", GRID, "", SLY, sly(), 0.0, &["fluid", "track", "constraints"], REST),
    ];
    for (tag, grid, id, fluid, eos, k, series, rest) in cases {
        let dir = scratch(tag);
        let values = dir.join("bns.values");
        let text = tip_numerics(&fuka_file(grid, &values, id, fluid, rest));
        let rf = crate::run::runfile::parse(&text).unwrap();
        write_values(&rf, &dir, &values, &two_stars(&eos, k), &eos, "Cold_PWPoly");
        let a = dir.join("out");
        crate::run::runner::run(&rf, "bns", &a, &[], |_| {}).unwrap();
        let o = crate::run::output::RunOutput::read(&a.join("bns.h5")).unwrap();
        let d = series_digest(&o, series);
        let want = TIP_DIGESTS.iter().find(|(t, _)| *t == tag).unwrap().1;
        println!("{tag}: digest {d} (recorded {want})");
        assert_eq!(d, want, "{tag}: the run differs from the recorded one");
        std::fs::remove_dir_all(&dir).ok();
    }
}

/// A FUKA import through a run file, end to end: `kind = "fuka"` with SLy in `[fluid]`, two levels with a chain of
/// boxes about each star from the run file's centres (the registry entry's positions), coupled to Z4c, tracked.
/// `roemer fuka-points`' points are evaluated (synthetically, in FUKA's units), the data checked against the EOS and
/// the run made; it equals `kind = "stars"` with the same EOS and stars (whose set-up is the same superposition,
/// without the round trip through FUKA's units) to round-off. Stopped and resumed it is computationally equivalent, and
/// a resume after the values file changed is refused, naming it (its SHA-256 in the checkpoint's identity).
#[test]
fn a_fuka_run_equals_superposed_stars() {
    let dir = scratch("run");
    let values = dir.join("bns.values");
    let rf = crate::run::runfile::parse(&fuka_file(GRID, &values, "", SLY, REST)).unwrap();
    let eos = sly();
    let stars = two_stars(&eos, 0.0);
    write_values(&rf, &dir, &values, &stars, &eos, "Cold_PWPoly");
    // the registry's entry: the stars' centres as its positions, for the chains
    let reg = crate::run::registry::Registry::builtin();
    let d = reg.initial_data_of(&rf).unwrap().unwrap();
    assert_eq!(d.positions(), vec![[-9.0, 0.0, 0.0], [9.0, 0.0, 0.0]]);
    assert!(d.as_any().unwrap().downcast_ref::<FukaImport>().is_some());
    let desc = crate::run::runner::describe(&rf);
    assert!(desc.contains("FUKA binary neutron star") && desc.contains("Cold_PWPoly") && desc.contains("one box of 21³ per star"), "{desc}");
    // the identity's inputs: the values file with its hash, no polytrope
    let id = crate::run::checkpoint::identity::Identity::of(&rf).unwrap();
    assert!(id.inputs.len() == 1 && id.inputs[0].path == values.display().to_string() && id.inputs[0].lorene_gamma_k.is_none());
    assert!(id.state.contains("kind = \"fuka\"") && id.state.contains("\"eos\" = \"sly\""), "{}", id.state);
    let st = format!(
        "{GRID}[initial_data]\nkind = \"stars\"\nrho_atm = 1e-10\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-9.0, 0.0, 0.0]\nvelocity = [0.0, 0.3, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [9.0, 0.0, 0.0]\nvelocity = [0.0, -0.3, 0.0]\n{SLY}{REST}"
    );
    let (a, b, c) = (dir.join("fuka"), dir.join("stars"), dir.join("resumed"));
    crate::run::runner::run(&rf, "bns", &a, &[], |_| {}).unwrap();
    crate::run::runner::run(&crate::run::runfile::parse(&st).unwrap(), "bns", &b, &[], |_| {}).unwrap();
    let read = |p: &Path| crate::run::output::RunOutput::read(&p.join("bns.h5")).unwrap();
    let (oa, ob) = (read(&a), read(&b));
    let star = oa.attr("star").unwrap();
    assert!(star.contains("FUKA binary neutron star") && star.contains("baryon mass"), "{star}");
    let mut worst = 0.0f64;
    for name in ["fluid", "track", "constraints"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.columns, sb.columns);
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            for (x, y) in ra.iter().zip(rb) {
                worst = worst.max((x - y).abs() / y.abs().max(1e-3));
            }
        }
    }
    let fl = oa.series("fluid").unwrap();
    let (m0, m1) = (fl.rows[0][3], fl.rows.last().unwrap()[3]);
    println!("FUKA import (synthetic SLy binary), chains following, to t = 1: rest mass {m0:.6} -> {m1:.6}; largest difference from kind = \"stars\" {worst:.2e}; {star}");
    assert!(worst < 1e-9, "imported and kind = \"stars\" differ by {worst:e}");
    assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} -> {m1}");
    // stopped and resumed: bit for bit
    let opts = crate::run::runner::RunOptions::default().stop_after_steps(Some(2)).checkpoint_minutes(1e9);
    crate::run::runner::run_with(&rf, "bns", &c, &[], &opts, |_| {}).unwrap();
    crate::run::runner::run(&rf, "bns", &c, &[], |_| {}).unwrap();
    let oc = read(&c);
    for name in ["fluid", "track", "constraints"] {
        let (sa, sc) = (oa.series(name).unwrap(), oc.series(name).unwrap());
        assert!(sa.rows.len() == sc.rows.len() && sa.rows.iter().flatten().zip(sc.rows.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: resumed differs");
    }
    // a resume after the data set changed at the same path is refused, naming the file
    let d2 = dir.join("changed");
    crate::run::runner::run_with(&rf, "bns", &d2, &[], &opts, |_| {}).unwrap();
    let mut moved = two_stars(&eos, 0.0);
    moved[0].velocity = [0.0, 0.31, 0.0];
    write_values(&rf, &dir, &values, &moved, &eos, "Cold_PWPoly");
    let e = crate::run::runner::run(&rf, "bns", &d2, &[], |_| {}).unwrap_err();
    assert!(e.contains("bns.values"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

// ---- with a tabulated EOS (the branch's three table tests, restored with the tabulated EOS's port) ----

/// A synthetic stellarcollapse table in a fresh directory (the cold polytrope K = 100, Γ = 2 with an ideal-gas
/// thermal part, β-equilibrium Y_e(ρ), cold slice at 10⁻³ MeV; as the TOV star of a table's run-file test).
fn table_dir(tag: &str) -> (std::path::PathBuf, std::path::PathBuf) {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let dir = scratch(tag);
    let table = dir.join("synthetic.h5");
    synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
    (dir, table)
}

const TABLE_REST: &str = "[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"track\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n";

fn table_fluid(table: &Path) -> String {
    format!("[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature = 0.001\natm_temperature = 0.001\n", table.display())
}

fn table_eos_of(rf: &crate::run::runfile::RunFile) -> Eos {
    rf.initial_data.imported().unwrap().fuka.unwrap().eos.unwrap().build().unwrap()
}

/// The values format with a table: the synthetic binary read back with Y_e; the comparison with the table finds
/// the data on its cold slice; FUKA's β-equilibrium at another temperature and a pressure 3 % off are refused; the
/// fluid starts with the table's cold pressures.
#[test]
fn reads_a_synthetic_fuka_binary_with_a_table() {
    let (dir, table) = table_dir("read-table");
    let values = dir.join("bns.values");
    let rf = crate::run::runfile::parse(&fuka_file(GRID, &values, "", &table_fluid(&table), TABLE_REST)).unwrap();
    let eos = table_eos_of(&rf);
    let stars = two_stars(&eos, 0.0);
    let raw = write_values(&rf, &dir, &values, &stars, &eos, "grhayl_eos_tabulated");
    let d = LoreneData::read(&values).unwrap();
    let f = d.info.fuka.as_ref().unwrap();
    assert!(f.has_ye && (f.t_beta / 1e-3 - 1.0).abs() < 1e-12);
    let Eos::Tabulated(t) = &eos else { unreachable!() };
    let (dp, de, dy) = eos_mismatch(&d, &eos);
    println!("synthetic FUKA data against the table: |dp/p| {dp:.2e}, |d eps| {de:.2e}, |d Ye| {dy:.2e}");
    assert!(dp < 1e-10 && de < 1e-12 && dy < 1e-13);
    let spec = rf.initial_data.imported().unwrap();
    let (d2, eos2) = LoreneData::load(&spec).unwrap();
    assert!(eos2.is_tabulated());
    let desc = d2.describe();
    assert!(desc.contains("FUKA binary neutron star") && desc.contains("T_beta = 0.001000 MeV") && desc.contains("of Ye"), "{desc}");
    let x = [-9.0, 0.0, 0.0];
    assert!((d2.primitive(x)[4] / t.table.cold_pressure(d2.sample(x).unwrap().rho) - 1.0).abs() < 1e-14);
    let mut hot = raw.clone();
    hot.scalars[11] = 0.01;
    hot.write(&values).unwrap();
    assert!(LoreneData::load(&spec).unwrap_err().contains("T_beta"));
    let mut off = raw.clone();
    for p in off.arrays[21].iter_mut() {
        *p *= 1.03;
    }
    off.write(&values).unwrap();
    assert!(LoreneData::load(&spec).unwrap_err().contains("not the same equation of state"));
    std::fs::remove_dir_all(&dir).ok();
}

/// FUKA's `grhayl_eos_tabulated` with a table whose cold slice has a kink inside the stars (as the crust–core
/// transition of APR): FUKA's p and Y_e come from GRHayL's 1D lookup of the slice, which extrapolates from the
/// nearest density node (several per cent at the kink); the check compares with that lookup and accepts the data
/// at the default eos_tolerance = 0.01, reports the difference from the table's own slice beside it, and the fluid
/// starts on the table's own cold pressure and β-equilibrium.
#[test]
fn grhayl_lookup_data_pass_the_check_at_a_kink() {
    let dir = scratch("kink-table");
    let table = dir.join("kinked.h5");
    crate::hydro::eos::tabulated::kinked([121, 31, 21], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
    let values = dir.join("bns.values");
    let rf = crate::run::runfile::parse(&fuka_file(GRID, &values, "", &table_fluid(&table), TABLE_REST)).unwrap();
    let eos = table_eos_of(&rf);
    let stars = two_stars(&eos, 0.0);
    write_values(&rf, &dir, &values, &stars, &eos, "grhayl_eos_tabulated");
    let d = LoreneData::read(&values).unwrap();
    let (dp, de, dy) = eos_mismatch(&d, &eos);
    let (rp, re, ry) = eos_mismatch_raw(&d, &eos);
    println!("FUKA-like data at a kink: against GRHayL's lookup |dp/p| {dp:.2e}, |d eps| {de:.2e}, |d Ye| {dy:.2e}; against the slice |dp/p| {rp:.2e}, |d eps| {re:.2e}, |d Ye| {ry:.2e}");
    assert!(dp < 1e-10 && de < 1e-12 && dy < 1e-13);
    assert!(rp > 0.01 && ry > 1e-4, "the kink lies inside the stars: {rp} {ry}");
    let spec = rf.initial_data.imported().unwrap();
    assert_eq!(spec.fuka.as_ref().unwrap().eos_tolerance, 0.01);
    let (d2, _) = LoreneData::load(&spec).unwrap();
    let desc = d2.describe();
    assert!(desc.contains("GRHayL's 1D lookup") && desc.contains("against the evolution's own cold slice"), "{desc}");
    let Eos::Tabulated(t) = &eos else { unreachable!() };
    for s in d2.samples.iter().filter(|s| s.rho > 0.0) {
        assert!((s.p / t.table.cold_pressure(s.rho) - 1.0).abs() < 1e-14);
    }
    // a point at the middle of the density cell with the largest jump, its pressure from the other node (round-off in
    // FUKA's density decides between the two): accepted; the same pressure a little off the middle: not
    let (r0, r1) = t.table.ranges()[0];
    let x = |i: usize, f: f64| (r0.ln() + (i as f64 + f) * (r1 / r0).ln() / 120.0).exp();
    let jump = |i: &usize| (t.table.cold_grhayl_other_node(x(*i, 0.5 + 1e-11), 1e-9).unwrap().0 / t.table.cold_grhayl_lookup(x(*i, 0.5 + 1e-11)).0 - 1.0).abs();
    let rho_max = d.rho_max();
    let i = (1..118).filter(|&i| x(i, 1.0) < rho_max && x(i, 0.0) > 1e-2 * rho_max).max_by(|a, b| jump(a).total_cmp(&jump(b))).unwrap();
    assert!(jump(&i) > 0.01, "{}", jump(&i));
    let mut tie = LoreneData::read(&values).unwrap();
    let k = tie.samples.iter().position(|s| s.rho == rho_max).unwrap();
    let k = if k == 0 { 1 } else { k - 1 };
    let mut put = |f: f64| {
        let rho = x(i, f);
        let (p, _, ye) = t.table.cold_grhayl_other_node(x(i, 0.5 + 1e-11), 1e-9).unwrap();
        (tie.samples[k].rho, tie.samples[k].p, tie.samples[k].eps, tie.samples[k].ye) = (rho, p, t.table.cold_grhayl_lookup(rho).1, ye);
        eos_mismatch(&tie, &eos)
    };
    let (on, off) = (put(0.5 + 1e-11), put(0.5 + 1e-6));
    println!("a point at a cell's middle with the other node's pressure: |dp/p| {:.2e}, |d Ye| {:.2e}; 1e-6 cells off it {:.2e}", on.0, on.2, off.0);
    assert!(on.0 < 1e-9 && on.1 < 1e-12 && on.2 < 1e-9 && off.0 > 0.01);
    // the same data checked as another EOS type (compared with the slice itself): refused
    let mut other = RawFuka::read(&values).unwrap();
    other.eos_type = "Cold_Table".into();
    other.write(&values).unwrap();
    assert!(LoreneData::load(&spec).unwrap_err().contains("not the same equation of state"));
    std::fs::remove_dir_all(&dir).ok();
}

/// The run file's keys with a table: one level runs on the cell-centred fluid, the polytrope's `gamma` is refused
/// beside it, and the table is one of the checkpoint identity's inputs (as the values file is).
#[test]
fn fuka_run_file_keys_with_a_table() {
    let (dir, table) = table_dir("keys-table");
    let one = "format = 2\n[grid]\nspacing = 1.0\npoints = 41\n";
    let tab = fuka_file(one, &dir.join("x.values"), "", &table_fluid(&table), TABLE_REST);
    let rf = crate::run::runfile::parse(&tab).unwrap();
    assert!(crate::run::runner::refined_fluid_run(&rf));
    assert!(crate::run::runfile::parse(&tab.replace("kind = \"fuka\"\n", "kind = \"fuka\"\ngamma = 2.0\n")).unwrap_err().contains("gamma"));
    std::fs::write(dir.join("x.values"), b"").unwrap();
    let inputs = crate::run::checkpoint::identity::inputs(&rf).unwrap();
    assert!(inputs.iter().any(|i| i.path.ends_with("synthetic.h5")), "{:?}", inputs.iter().map(|i| &i.path).collect::<Vec<_>>());
    std::fs::remove_dir_all(&dir).ok();
}

/// A FUKA import with a table end to end: two levels with a chain of boxes about each star, coupled to Z4c,
/// tracked; it equals `kind = "stars"` with the same table to round-off, the cells start with Y_e of the cold
/// slice's β-equilibrium, and the series equal the recorded ones.
#[test]
fn a_fuka_run_equals_superposed_table_stars() {
    let (dir, table) = table_dir("run-table");
    let values = dir.join("bns.values");
    // (both runs with the branch tip's numerics, [`tip_numerics`]: the digest was recorded with them)
    let rf = crate::run::runfile::parse(&tip_numerics(&fuka_file(GRID, &values, "", &table_fluid(&table), TABLE_REST))).unwrap();
    let eos = table_eos_of(&rf);
    let stars = two_stars(&eos, 0.0);
    write_values(&rf, &dir, &values, &stars, &eos, "grhayl_eos_tabulated");
    let ft = crate::run::runner::build_fluid_tree(&rf).unwrap();
    let Eos::Tabulated(t) = eos else { unreachable!() };
    let f1 = &ft.fluids[1][0];
    let mid = (10 * 20 + 10) * 20 + 10;
    assert!((f1.ye[mid] - t.table.cold_ye(f1.q[mid][0])).abs() < 1e-14, "Ye {} vs {}", f1.ye[mid], t.table.cold_ye(f1.q[mid][0]));
    let st = format!(
        "{GRID}[initial_data]\nkind = \"stars\"\nrho_atm = 1e-10\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-9.0, 0.0, 0.0]\nvelocity = [0.0, 0.3, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [9.0, 0.0, 0.0]\nvelocity = [0.0, -0.3, 0.0]\n{}{TABLE_REST}",
        table_fluid(&table)
    );
    let (a, b) = (dir.join("fuka"), dir.join("stars"));
    crate::run::runner::run(&rf, "bns", &a, &[], |_| {}).unwrap();
    crate::run::runner::run(&crate::run::runfile::parse(&tip_numerics(&st)).unwrap(), "bns", &b, &[], |_| {}).unwrap();
    let read = |p: &Path| crate::run::output::RunOutput::read(&p.join("bns.h5")).unwrap();
    let (oa, ob) = (read(&a), read(&b));
    let mut worst = 0.0f64;
    for name in ["fluid", "track", "constraints"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!((&sa.columns, sa.rows.len()), (&sb.columns, sb.rows.len()));
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            for (x, y) in ra.iter().zip(rb) {
                worst = worst.max((x - y).abs() / y.abs().max(1e-3));
            }
        }
    }
    let digest = series_digest(&oa, &["fluid", "track", "constraints"]);
    println!("FUKA import with a table: largest difference from kind = \"stars\" {worst:.2e}; series digest {digest} (recorded 6806f903b1751a3a)");
    assert!(worst < 1e-9, "imported and kind = \"stars\" differ by {worst:e}");
    // (8cdee8bd2050471a before Γ̃ⁱ of new initial data was right on the outer two layers of a box, 26 December 2026)
    assert_eq!(digest, "6806f903b1751a3a", "the table run's series differ from the recorded ones");
    std::fs::remove_dir_all(&dir).ok();
}

// ---- the frontier reproduction's combination (0.10): M1 with FUKA data and a table, the atmosphere's bounds ----

/// A synthetic table with the neutrino rates' composition (as the M1 run-file test's), in a fresh directory.
fn m1_table_dir(tag: &str) -> (std::path::PathBuf, std::path::PathBuf) {
    use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
    let dir = scratch(tag);
    let table = dir.join("synthetic_m1.h5");
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3);
    t.set_composition(crate::hydro::neutrinos::model_composition);
    t.write_stellarcollapse(&table, 0.0).unwrap();
    (dir, table)
}

const M1_REST: &str = "[neutrinos]\nscheme = \"m1\"\nclosure = \"minerbo\"\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"track\"\nevery = 0.25\n[[observe]]\nkind = \"neutrinos\"\nevery = 0.25\nradii = [12.0]\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n";

/// The paper's atmosphere (Wen et al. 2026, eqs. 4 and 6) on the test's grid: ρ_atm (r0/r)^6 beyond r0 = 4, never
/// below the table's lowest density (reached at r ≈ 18.6), T_atm = 0.01 MeV (r0/r)^1.5, never below the table's
/// lowest temperature 10⁻³ MeV (reached at the same radius).
const FRONTIER_ATM: &str = "[fluid.atmosphere]\nprofile = { r0 = 4.0, power = 6.0 }\nrho_floor = \"table\"\ntemperature_power = 1.5\n";

fn m1_fluid(table: &Path, atm_temperature: f64) -> String {
    format!("[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature = 0.001\natm_temperature = {atm_temperature}\n", table.display())
}

/// `[neutrinos]` (M1, and leakage) with FUKA data and a table (the frontier reproduction's combination, refused before):
/// accepted and described; the cells start in the table's cold β-equilibrium at FUKA's T_beta (Y_e and T of the
/// data, as the TOV stars' cells do), the radiation at zero (M1's default, `initial = "zero"`); a binary with one
/// chain of boxes per star following it, coupled to Z4c, M1 on, runs, and stopped with a checkpoint and resumed
/// is computationally equivalent to the run straight through. Without a table (SLy) `[neutrinos]` is still refused.
#[test]
fn m1_with_fuka_data_and_a_table_stops_and_resumes_bit_for_bit() {
    let (dir, table) = m1_table_dir("m1");
    let values = dir.join("bns.values");
    let text = fuka_file(GRID, &values, "", &m1_fluid(&table, 0.001), M1_REST);
    let rf = crate::run::runfile::parse(&text).unwrap();
    let eos = table_eos_of(&rf);
    let stars = two_stars(&eos, 0.0);
    write_values(&rf, &dir, &values, &stars, &eos, "grhayl_eos_tabulated");
    assert!(matches!(crate::hydro::neutrinos::piece::of(&rf).unwrap(), Some(crate::hydro::neutrinos::piece::NeutrinoSpec::M1(m)) if m.initial == crate::hydro::m1::Initial::Zero));
    let d = crate::run::runner::describe(&rf);
    assert!(d.contains("FUKA binary neutron star") && d.contains("neutrinos: M1 transport") && d.contains("radiation zero at the start"), "{d}");
    // leakage too; without a table refused, naming fuka
    assert!(crate::run::runfile::parse(&text.replace("scheme = \"m1\"\nclosure = \"minerbo\"", "scheme = \"leakage\"").replace("radii = [12.0]\n", "")).is_ok());
    let sly_text = fuka_file(GRID, &values, "", SLY, M1_REST);
    assert!(crate::run::runfile::parse(&sly_text).unwrap_err().contains("needs a tabulated equation of state"));
    // the start: Y_e of the cold slice's β-equilibrium, T = T_beta, no radiation
    let ft = crate::run::runner::build_fluid_tree(&rf).unwrap();
    assert!(ft.m1.is_some());
    let Eos::Tabulated(t) = eos else { unreachable!() };
    let f1 = &ft.fluids[1][0];
    let mid = (10 * 20 + 10) * 20 + 10;
    assert!(f1.q[mid][0] > 1e-4);
    assert!((f1.ye[mid] - t.table.cold_ye(f1.q[mid][0])).abs() < 1e-14 && (f1.temp[mid].exp() / 1e-3 - 1.0).abs() < 1e-6, "Ye {}, T {}", f1.ye[mid], f1.temp[mid].exp());
    assert!(ft.fluids.iter().flatten().all(|f| f.rad.iter().flatten().all(|v| *v == 0.0)));
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    crate::run::runner::run(&rf, "bns", &a, &[], |_| {}).unwrap();
    let opts = crate::run::runner::RunOptions::default().stop_after_steps(Some(2)).checkpoint_minutes(1e9);
    crate::run::runner::run_with(&rf, "bns", &b, &[], &opts, |_| {}).unwrap();
    let ck = crate::run::checkpoint::read(&b.join("checkpoints/bns.ckpt"), &|_| true).unwrap();
    for s in ["m1.rad", "m1.chi", "m1.boundary", "m1.counters", "fluid.ye", "fluid.temp"] {
        assert!(ck.section(s).is_some_and(|s| s.as_f64().is_some_and(|v| !v.is_empty())), "{s}");
    }
    crate::run::runner::run(&rf, "bns", &b, &[], |_| {}).unwrap();
    let read = |p: &Path| crate::run::output::RunOutput::read(&p.join("bns.h5")).unwrap();
    let (oa, ob) = (read(&a), read(&b));
    for name in ["fluid", "track", "neutrinos", "constraints"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert!(sa.rows.len() == sb.rows.len() && sa.rows.iter().flatten().zip(sb.rows.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: resumed differs");
    }
    let nu = oa.series("neutrinos").unwrap();
    let fl = oa.series("fluid").unwrap();
    let last = nu.rows.last().unwrap();
    println!(
        "FUKA binary with a table and M1, chains following, coupled, to t = 1: rest mass {:.6} -> {:.6}; through r = 12: L = {:.3e} {:.3e} {:.3e} erg/s; resumed equals straight bit for bit",
        fl.rows[0][3],
        fl.rows.last().unwrap()[3],
        last[1],
        last[2],
        last[3]
    );
    assert!(nu.rows.iter().flatten().all(|v| v.is_finite()));
    std::fs::remove_dir_all(&dir).ok();
}

/// The atmosphere's bounds (Wen et al. 2026, eqs. 4 and 6): `rho_floor = "table"` is the table's lowest density,
/// `temperature_power` the fall-off of T_atm; the keys are checked (a floor or a power without a profile, "table" or
/// the power without a table, a floor below the table, a non-positive power, and with a table a fall-off that leaves
/// the table within the grid without a floor are refused); they enter the identity only when given. The tree starts
/// with the far cells at the table's lowest density and temperature, the cells inside r0 at ρ_atm and T_atm, and
/// between them the profiles of eqs. 4 and 6, computationally equivalent to what `Atmosphere::rho_at` and `lt_at` give
/// them.
#[test]
fn the_atmosphere_bounded_by_the_table() {
    let (dir, table) = m1_table_dir("atm");
    let values = dir.join("bns.values");
    let base = fuka_file(GRID, &values, "", &m1_fluid(&table, 0.01), M1_REST);
    let text = format!("{base}{FRONTIER_ATM}");
    let rf = crate::run::runfile::parse(&text).unwrap();
    let eos = table_eos_of(&rf);
    let Eos::Tabulated(t) = eos else { unreachable!() };
    let [(r_min, _), (t_min, _), _] = t.table.ranges();
    let a = rf.evolution.atmosphere;
    assert_eq!((a.profile, a.rho_floor, a.temperature_power), (Some((4.0, 6.0)), Some(r_min), Some(1.5)));
    let stars = two_stars(&eos, 0.0);
    write_values(&rf, &dir, &values, &stars, &eos, "grhayl_eos_tabulated");
    let id = crate::run::checkpoint::identity::Identity::of(&rf).unwrap();
    assert!(id.numerics.contains("rho_floor = ") && id.numerics.contains("temperature_power = 1.5"), "{}", id.numerics);
    let plain = crate::run::runfile::parse(&base).unwrap();
    let id0 = crate::run::checkpoint::identity::Identity::of(&plain).unwrap();
    assert!(!id0.numerics.contains("rho_floor") && !format!("{:?}", plain.evolution.atmosphere).contains("rho_floor"));
    for (bad, want) in [
        (text.replace("profile = { r0 = 4.0, power = 6.0 }\n", ""), "needs profile"),
        (text.replace("temperature_power = 1.5", "temperature_power = 0.0"), "temperature_power = 0.0: use a number > 0"),
        (text.replace("rho_floor = \"table\"", "rho_floor = \"lowest\""), "\"table\""),
        (text.replace("rho_floor = \"table\"", "rho_floor = 1e-16"), "below the table's lowest density"),
        (text.replace("rho_floor = \"table\"\n", ""), "falls below the table's lowest density"),
        (text.replace("rho_floor = \"table\"\n", "").replace("power = 6.0", "power = 1.0"), "temperature_power"),
    ] {
        if want == "temperature_power" {
            // a fall-off that stays inside the table needs no floor
            assert!(crate::run::runfile::parse(&bad).is_ok());
            continue;
        }
        let e = crate::run::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{want}: {e}");
    }
    let sly = format!("{}{FRONTIER_ATM}", fuka_file(GRID, &values, "", SLY, REST));
    assert!(crate::run::runfile::parse(&sly).unwrap_err().contains("needs a tabulated equation of state"));
    assert!(crate::run::runfile::parse(&sly.replace("temperature_power = 1.5\n", "")).unwrap_err().contains("needs a tabulated equation of state"));
    assert!(crate::run::runfile::parse(&sly.replace("rho_floor = \"table\"\n", "")).unwrap_err().contains("temperature_power applies to a tabulated"));
    // the start
    let ft = crate::run::runner::build_fluid_tree(&rf).unwrap();
    let f0 = &ft.fluids[0][0];
    let (mut floor, mut inner, mut between) = (0, 0, 0);
    for p in 0..f0.u.len() {
        let x = f0.centre_of(p);
        if f0.q[p][0] > 1.01 * a.rho_at(1e-10, x) {
            continue;
        }
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let lt = a.lt_at(&eos, x);
        assert_eq!((f0.q[p][0].to_bits(), f0.temp[p].to_bits()), (a.rho_at(1e-10, x).to_bits(), lt.to_bits()), "cell at r = {r}");
        if r <= 4.0 {
            assert!(f0.q[p][0] == 1e-10 && lt == eos.atm_lt() && (lt.exp() / 0.01 - 1.0).abs() < 1e-12);
            inner += 1;
        } else if f0.q[p][0] == r_min {
            assert!(r > 18.0 && (lt.exp() / t_min - 1.0).abs() < 1e-12);
            floor += 1;
        } else {
            assert!((f0.q[p][0] / (1e-10 * (4.0 / r).powi(6)) - 1.0).abs() < 1e-12 && (lt.exp() / (0.01 * (4.0 / r).powf(1.5)) - 1.0).abs() < 1e-12);
            between += 1;
        }
    }
    println!("the atmosphere on level 0: {inner} cells inside r0 at rho_atm and T_atm, {between} on the profiles of eqs. 4 and 6, {floor} at the table's lowest density {r_min:.3e} and temperature {t_min:.3e} MeV");
    assert!(floor > 1000 && between > 1000);
    std::fs::remove_dir_all(&dir).ok();
}
