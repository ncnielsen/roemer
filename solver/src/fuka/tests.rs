use super::*;
use crate::eos::tabulated::{model::IdealModel, synthetic};
use crate::fluid3d::Tov;
use crate::fluid_tree::stars::MovingStar;
use crate::lorene::{points_of, write_points_in};

/// A synthetic stellarcollapse table in a fresh directory (the cold polytrope K = 100, Γ = 2 with an ideal-gas
/// thermal part, β-equilibrium Y_e(ρ), cold slice at 10⁻³ MeV; as the TOV star of a table's run-file test).
fn table_dir(tag: &str) -> (std::path::PathBuf, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("nr-fuka-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic.h5");
    synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
    (dir, table)
}

/// Two stars of the table, at x = ∓9 moving with v_y = ±0.3 (as LORENE's follow test).
fn two_stars(eos: &Eos) -> [MovingStar; 2] {
    let tov = || Tov::solve_eos(eos, 0.0, 1.28e-3);
    [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }]
}

const GRID: &str = "format = 2\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\nchains_from = 1\nchain_points = 21\n";
const REST: &str = "[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"track\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n";

fn fuka_file(values: &Path, table: &Path, extra: &str) -> String {
    format!(
        "{GRID}[initial_data]\nkind = \"fuka\"\nfile = \"{}\"\n{extra}[[initial_data.star_centre]]\nposition = [-9.0, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [9.0, 0.0, 0.0]\n[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature = 0.001\natm_temperature = 0.001\n{REST}",
        values.display(),
        table.display()
    )
}

/// The values format and its conversion: a synthetic binary written in FUKA's units (Cactus constants) and
/// conventions, read back in the software's (IAU G M_sun): every field to round-off, the header's centres, radii
/// and masses, Y_e; the comparison with the table finds the data on its cold slice; another cold temperature, a
/// pressure 3% off, values of the other exporter and points of LORENE's unit are refused.
#[test]
fn reads_a_synthetic_fuka_binary() {
    let (dir, table) = table_dir("read");
    let values = dir.join("bns.values");
    let rf = crate::runfile::parse(&fuka_file(&values, &table, "")).unwrap();
    let crate::runfile::InitialDataSpec::Lorene(spec) = &rf.initial_data else { panic!() };
    assert_eq!(spec.kind(), "fuka");
    let eos = spec.fuka.as_ref().unwrap().eos.as_ref().unwrap().build().unwrap();
    let stars = two_stars(&eos);
    let pts = points_of(&rf).unwrap();
    let pp = dir.join("bns.points");
    write_points_in(&pp, &pts, km_per_unit()).unwrap();
    let raw = RawFuka::synthetic_binary(&pp, &stars, &eos, "grhayl_eos_tabulated").unwrap();
    raw.write(&values).unwrap();
    assert!(is_fuka_values(&values) && !is_fuka_values(&pp));
    // (bit for bit: Y_e is NaN outside the stars)
    let back = RawFuka::read(&values).unwrap();
    assert!(back.arrays.iter().flatten().zip(raw.arrays.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()) && back.scalars == raw.scalars && back.eos_type == raw.eos_type);
    let d = LoreneData::read(&values).unwrap();
    let f = d.info.fuka.as_ref().unwrap();
    // FUKA's units against the software's: 7e-5 in length, 3e-4 in density
    println!("FUKA's units over the software's: length {:.8}, density {:.8}, mass {:.8}", f.unit_ratios[0], f.unit_ratios[1], f.unit_ratios[2]);
    assert!((f.unit_ratios[0] - 1.0).abs() < 1e-4 && (f.unit_ratios[1] - 1.0).abs() < 1e-3 && f.unit_ratios[0] != 1.0);
    assert!(f.has_ye && (f.t_beta / 1e-3 - 1.0).abs() < 1e-12);
    let c = d.info.centres.unwrap();
    assert!((c[0][0] + 9.0).abs() < 1e-12 && (c[1][0] - 9.0).abs() < 1e-12 && (d.info.separation - 18.0).abs() < 1e-12);
    assert!((d.info.radii[1][2] - stars[1].tov.radius_isotropic).abs() < 1e-12);
    assert!((d.info.baryon_masses[0] / stars[0].tov.rest_mass - 1.0).abs() < 1e-12);
    assert!((d.info.adm_mass / (2.0 * stars[0].tov.mass) - 1.0).abs() < 1e-12);
    assert_eq!(d.len(), pts.len());
    let t = match &eos {
        Eos::Tabulated(t) => t.table,
        _ => unreachable!(),
    };
    for &x in pts.iter().step_by(31) {
        let s = d.sample(x).unwrap();
        let ((g, k, alpha, beta), q) = crate::fluid_tree::stars::superposed(&stars, x);
        // (the points go through km and back, and the boosted stars' K_ij are sensitive to that: 10⁻¹³ absolute)
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs() + 1e-12;
        assert!(close(s.alpha, alpha) && (0..6).all(|i| close(s.g[i], g[i]) && close(s.k[i], k[i])) && (0..3).all(|i| close(s.beta[i], beta[i]) && close(s.v[i], q[1 + i])), "{x:?}: {s:?} vs {g:?} {k:?} {alpha} {beta:?} {q:?}");
        let strict = |a: f64, b: f64| (a - b).abs() <= 1e-13 * b.abs();
        assert!(strict(s.rho, q[0]) && strict(s.p, q[4]), "{x:?}: {} {} / {} {}", s.rho, q[0], s.p, q[4]);
        if q[0] > 0.0 {
            assert!(strict(s.ye, t.cold_ye(q[0])) && strict(s.eps, t.cold_eps(q[0])));
        }
    }
    // the evolution's EOS: the data lie on its cold slice
    let (dp, de, dy) = eos_mismatch(&d, &eos);
    println!("synthetic FUKA data against the table: |dp/p| {dp:.2e}, |d eps| {de:.2e}, |d Ye| {dy:.2e}");
    assert!(dp < 1e-10 && de < 1e-12 && dy < 1e-13);
    let (d2, eos2) = LoreneData::load(spec).unwrap();
    assert!(eos2.is_tabulated());
    let desc = d2.describe();
    assert!(desc.contains("FUKA binary neutron star") && desc.contains("T_beta = 0.001000 MeV") && desc.contains("of Ye"), "{desc}");
    // FUKA's β-equilibrium at another temperature than the run file's cold slice
    let mut hot = raw.clone();
    hot.scalars[11] = 0.01;
    hot.write(&values).unwrap();
    assert!(LoreneData::load(spec).unwrap_err().contains("T_beta"));
    // a pressure 3 % above the table's: refused, accepted with a larger tolerance
    let mut off = raw.clone();
    for p in off.arrays[21].iter_mut() {
        *p *= 1.03;
    }
    off.write(&values).unwrap();
    let e = LoreneData::load(spec).unwrap_err();
    assert!(e.contains("not the same equation of state"), "{e}");
    let loose = crate::runfile::parse(&fuka_file(&values, &table, "eos_tolerance = 0.05\n")).unwrap();
    let crate::runfile::InitialDataSpec::Lorene(ls) = &loose.initial_data else { panic!() };
    let (d3, _) = LoreneData::load(ls).unwrap();
    // the pressures the fluid starts with are the table's, not the data's
    let x = [-9.0, 0.0, 0.0];
    assert!((d3.primitive(x)[4] / t.cold_pressure(d3.sample(x).unwrap().rho) - 1.0).abs() < 1e-14);
    // points of LORENE's unit of length; values of lorene-export with kind = "fuka" and the reverse
    let mut lorene_units = raw.clone();
    lorene_units.km_per_unit = crate::lorene::units::length_km();
    lorene_units.write(&values).unwrap();
    assert!(LoreneData::read(&values).unwrap_err().contains("fuka-points"));
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    crate::lorene::RawValues::synthetic_tov(&pp, &tov).unwrap().write(&values).unwrap();
    assert!(LoreneData::load(spec).unwrap_err().contains("use kind = \"lorene\""));
    raw.write(&values).unwrap();
    let lorene = crate::runfile::parse(&format!("{GRID}[initial_data]\nkind = \"lorene\"\nfile = \"{}\"\n[[initial_data.star_centre]]\nposition = [-9.0, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [9.0, 0.0, 0.0]\n{REST}", values.display())).unwrap();
    let crate::runfile::InitialDataSpec::Lorene(lspec) = &lorene.initial_data else { panic!() };
    assert!(LoreneData::load(lspec).unwrap_err().contains("use kind = \"fuka\""));
    std::fs::remove_dir_all(&dir).ok();
}

/// The run file's keys for `kind = "fuka"`: an equation of state is required (a table, a piecewise polytrope, or
/// a Γ-law), the polytrope's keys are refused beside a table, the tolerance is checked, and a LORENE spec keeps
/// the checkpoint identity it had.
#[test]
fn fuka_run_file_keys() {
    let (dir, table) = table_dir("keys");
    let v = dir.join("x.values");
    let base = "format = 2\n[grid]\nspacing = 1.0\npoints = 41\n[evolution]\nt_end = 1.0\n[initial_data]\nkind = \"fuka\"\nfile = \"x.values\"\n";
    assert!(crate::runfile::parse(base).unwrap_err().contains("needs the evolution's equation of state"));
    let rf = crate::runfile::parse(&format!("{base}gamma = 2.0\n")).unwrap();
    let crate::runfile::InitialDataSpec::Lorene(s) = &rf.initial_data else { panic!() };
    assert_eq!(s.fuka, Some(crate::runfile::FukaSpec { eos: None, gamma: 2.0, eos_tolerance: 0.01 }));
    assert!(rf.initial_data.is_star() && !crate::runner::refined_fluid_run(&rf));
    let rf = crate::runfile::parse(&format!("{base}eos = \"sly\"\ngamma_th = 1.8\neos_tolerance = 0.02\ninitial_gauge = \"standard\"\n")).unwrap();
    let crate::runfile::InitialDataSpec::Lorene(s) = &rf.initial_data else { panic!() };
    let f = s.fuka.as_ref().unwrap();
    assert!(f.eos.as_ref().unwrap().name == "sly" && f.eos.as_ref().unwrap().gamma_th == 1.8 && f.eos_tolerance == 0.02 && !s.gauge_from_data);
    assert!(crate::runfile::parse(&format!("{base}eos = \"sly\"\ngamma = 2.0\n")).unwrap_err().contains("gamma"));
    assert!(crate::runfile::parse(&format!("{base}gamma = 2.0\neos_tolerance = 2.0\n")).unwrap_err().contains("eos_tolerance"));
    assert!(crate::runfile::parse(&format!("{base}gamma = 2.0\ninitial_gauge = \"lorene\"\n")).unwrap_err().contains("use \"fuka\""));
    // with a table: one level runs on the cell-centred fluid; the polytrope's keys are refused beside it
    let tab = fuka_file(&v, &table, "");
    let rf = crate::runfile::parse(&tab).unwrap();
    assert!(crate::runner::refined_fluid_run(&rf));
    assert!(crate::runfile::parse(&tab.replace("kind = \"fuka\"\n", "kind = \"fuka\"\ngamma = 2.0\n")).unwrap_err().contains("leave gamma out"));
    // LORENE's spec prints as before (checkpoint identity)
    let l = crate::runfile::parse(&base.replace("\"fuka\"", "\"lorene\"")).unwrap();
    assert_eq!(format!("{:?}", l.initial_data), "Lorene(LoreneSpec { file: \"x.values\", rho_atm: 1e-10, gauge_from_data: true, star_centres: [] })");
    assert!(format!("{:?}", rf.initial_data).contains("fuka: FukaSpec"));
    std::fs::remove_dir_all(&dir).ok();
}

/// A FUKA import through a run file, end to end (roadmap 0.10): `kind = "fuka"` with a synthetic table in
/// `[fluid.eos]`, two levels with a chain of boxes about each star from the run file's centres, coupled to Z4c,
/// tracked. `nr-run fuka-points`' points are evaluated (synthetically, in FUKA's units), the data checked against
/// the table and the run made; it equals `kind = "stars"` with the same table and stars (whose set-up is the same
/// superposition, without the round trip through FUKA's units) to round-off, and the cells start with Y_e of the
/// cold slice's β-equilibrium.
#[test]
fn a_fuka_run_equals_superposed_table_stars() {
    let (dir, table) = table_dir("run");
    let values = dir.join("bns.values");
    let text = fuka_file(&values, &table, "");
    let rf = crate::runfile::parse(&text).unwrap();
    let crate::runfile::InitialDataSpec::Lorene(spec) = &rf.initial_data else { panic!() };
    let eos = spec.fuka.as_ref().unwrap().eos.as_ref().unwrap().build().unwrap();
    let stars = two_stars(&eos);
    let pp = dir.join("bns.points");
    write_points_in(&pp, &points_of(&rf).unwrap(), km_per_unit()).unwrap();
    RawFuka::synthetic_binary(&pp, &stars, &eos, "grhayl_eos_tabulated").unwrap().write(&values).unwrap();
    let desc = crate::runner::describe(&rf);
    assert!(desc.contains("FUKA binary neutron star"), "{desc}");
    let ft = crate::runner::build_fluid_tree(&rf).unwrap();
    let Eos::Tabulated(t) = eos else { unreachable!() };
    let f1 = &ft.fluids[1][0];
    let mid = (10 * 20 + 10) * 20 + 10;
    assert!((f1.ye[mid] - t.table.cold_ye(f1.q[mid][0])).abs() < 1e-14, "Ye {} vs {}", f1.ye[mid], t.table.cold_ye(f1.q[mid][0]));
    let st = format!(
        "{GRID}[initial_data]\nkind = \"stars\"\nrho_atm = 1e-10\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-9.0, 0.0, 0.0]\nvelocity = [0.0, 0.3, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [9.0, 0.0, 0.0]\nvelocity = [0.0, -0.3, 0.0]\n[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature = 0.001\natm_temperature = 0.001\n{REST}",
        table.display()
    );
    let (a, b) = (dir.join("fuka"), dir.join("stars"));
    crate::runner::run(&rf, "bns", &a, &[], |_| {}).unwrap();
    crate::runner::run(&crate::runfile::parse(&st).unwrap(), "bns", &b, &[], |_| {}).unwrap();
    let read = |p: &Path| crate::output::RunOutput::read(&p.join("bns.h5")).unwrap();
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
    println!("FUKA import (synthetic table binary), chains following, to t = 1: rest mass {m0:.6} -> {m1:.6}; largest difference from kind = \"stars\" {worst:.2e}; {star}");
    assert!(worst < 1e-9, "imported and kind = \"stars\" differ by {worst:e}");
    assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} -> {m1}");
    std::fs::remove_dir_all(&dir).ok();
}
