use super::*;

/// Two stars, one chain of boxes each (a small, short run): the run file parses, `check` describes the chains and
/// the fluid's memory, the boxes start on the stars, and the run gives the observers' columns.
const TWO_STARS: &str = r#"
format = 2
[grid]
spacing = 1.0
points = 41
levels = 2
chains_from = 1
chain_points = 21
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.05, 0.0]
[[initial_data.star]]
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.05, 0.0]
[evolution]
t_end = 1.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "track"
every = 0.5
[[observe]]
kind = "constraints"
every = 0.5
"#;

#[test]
fn two_stars_with_chains_from_a_run_file() {
    let rf = crate::runfile::parse(TWO_STARS).unwrap();
    assert!(refined_fluid_run(&rf));
    let d = describe(&rf);
    println!("{d}");
    assert!(d.contains("levels 2.. one box of 21³ per star") && d.contains("fluid on every box (cell-centred, refluxing at the level interfaces, Cowling)"), "{d}");
    // on the GPU, `check` also gives the card's memory
    let g = describe(&crate::runfile::parse(&TWO_STARS.replace("cowling = true", "cowling = true\ndevice = \"gpu\"")).unwrap());
    println!("{g}");
    assert!(!d.contains("on the GPU") && g.contains("on the GPU about 0.12 GB of its memory"), "{g}");
    let ft = build_fluid_tree(&rf).unwrap();
    assert_eq!(ft.tree.levels.iter().map(|l| l.len()).collect::<Vec<_>>(), [1, 2]);
    assert_eq!(ft.tree.levels[1][0].origin, [-10.0, 0.0, 0.0]);
    // both stars are on the fine boxes: the density at their centres is the central density
    for x in [[-10.0, 0.0, 0.0], [10.0, 0.0, 0.0]] {
        assert!((ft.density_at(x) / 1.28e-3 - 1.0).abs() < 0.01, "{}", ft.density_at(x));
    }
    let dir = std::env::temp_dir().join(format!("nr_two_stars_{}", std::process::id()));
    run(&rf, "two", &dir, &[], |_| {}).unwrap();
    let o = RunOutput::read(&dir.join("two.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    let tr = o.series("track").unwrap();
    assert_eq!(tr.columns, ["t", "x1", "y1", "z1", "x2", "y2", "z2"]);
    let last = tr.rows.last().unwrap();
    println!("two stars: tracked at t = 1: {last:?}");
    // each star's centre near its start (Cowling: the boosted star moves through its frozen field only a little)
    assert!((last[1] + 10.0).abs() < 0.2 && (last[4] - 10.0).abs() < 0.2, "{last:?}");
    let f = o.series("fluid").unwrap();
    let (m0, m1) = (f.rows[0][3], f.rows.last().unwrap()[3]);
    assert!((m1 / m0 - 1.0).abs() < 1e-4, "rest mass {m0} → {m1}");
    // stars that overlap, or a star that does not fit, are refused
    let overlap = TWO_STARS.replace("position = [10.0, 0.0, 0.0]", "position = [-2.0, 0.0, 0.0]");
    assert!(run(&crate::runfile::parse(&overlap).unwrap(), "x", &dir, &[], |_| {}).unwrap_err().contains("overlap"));
    let outside = TWO_STARS.replace("position = [10.0, 0.0, 0.0]", "position = [15.0, 0.0, 0.0]");
    assert!(run(&crate::runfile::parse(&outside).unwrap(), "x", &dir, &[], |_| {}).unwrap_err().contains("does not fit"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Test 5: a refined fluid run (a TOV star on two levels, coupled to Z4c, the finer box following it) stopped
/// with a checkpoint and resumed gives the same output as the run straight through, bit for bit (the series and
/// the 3D output files).
#[test]
fn a_refined_star_stops_and_resumes_bit_for_bit() {
    let text = r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
follow = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[evolution]
t_end = 1.5
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "fields"
every = 0.75
fields = ["rho", "alpha", "H"]
"#;
    let rf = crate::runfile::parse(text).unwrap();
    let base = std::env::temp_dir().join(format!("nr_refined_star_{}", std::process::id()));
    let (a, b) = (base.join("straight"), base.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
    assert!(b.join("checkpoints/star.ckpt").exists());
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    for name in ["fluid", "constraints"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
    for f in ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"] {
        assert_eq!(std::fs::read(a.join(f)).unwrap(), std::fs::read(b.join(f)).unwrap(), "{f}");
    }
    let fl = oa.series("fluid").unwrap();
    println!("refined star (2 levels, coupled): rho_c {:.6e} → {:.6e}, rest mass {:.6} → {:.6}", fl.rows[0][1], fl.rows.last().unwrap()[1], fl.rows[0][3], fl.rows.last().unwrap()[3]);
    assert!((fl.rows.last().unwrap()[1] / fl.rows[0][1] - 1.0).abs() < 0.02);
    std::fs::remove_dir_all(&base).ok();
}

/// Test 6: a refined collapse to a black hole (the unstable star U0 with an inward kick 0.15·r/R, three levels down
/// to h = 0.125, coupled to Z4c): the horizon forms (t = 26 on 14 Dec 2026), the hydro-excision acts inside it, and
/// the run goes on past it with the black hole's mass settling (M_irr 1.487 at t = 45; the one-level run with the
/// kick 0.05 at h = 0.25 settles at 1.4735) and the matter outside the horizon falling in (1.5e-3 left at t = 45, of
/// a rest mass of 1.54). The kick 0.05 of the one-level test does not collapse this star on this grid by t = 55 (it
/// bounces at t ≈ 21: the star's surface lies on the coarse level, h = 0.5). About seven minutes with 6 threads.
#[test]
#[ignore = "about seven minutes; run with --ignored"]
fn a_refined_collapse_continues_past_horizon_formation() {
    let text = r#"
format = 2
[grid]
spacing = 0.5
points = 25
levels = 3
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 7.993e-3
rho_atm = 1e-10
velocity = -0.15
[evolution]
t_end = 45.0
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.5
level = 2
"#;
    let rf = crate::runfile::parse(text).unwrap();
    println!("{}", describe(&rf));
    let dir = std::env::temp_dir().join(format!("nr_refined_collapse_{}", std::process::id()));
    let mut log = Vec::new();
    let r = run(&rf, "collapse", &dir, &[], |l| {
        println!("{l}");
        log.push(l.to_string())
    });
    let o = RunOutput::read(&dir.join("collapse.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    for (h, f) in o.series("horizon").unwrap().rows.iter().zip(&o.series("fluid").unwrap().rows) {
        println!("t = {}: rho_c {:.4e}, alpha_c {:.4}, rest mass {:.5}; horizon M_irr {:.5}, radius {:.4}", f[0], f[1], f[4], f[3], h[1], h[2]);
    }
    r.unwrap();
    assert_eq!(o.attr("result"), Some("completed to t = 45"));
    let note = o.attr("fluid_excision").expect("the excision acted");
    println!("{note}");
    let hz = &o.series("horizon").unwrap().rows;
    let first = hz.iter().find(|r| r[1].is_finite()).expect("a horizon forms");
    let last = hz.last().unwrap();
    let fl = &o.series("fluid").unwrap().rows;
    println!("refined collapse: horizon first at t = {} (M_irr {:.5}), at t = {}: M_irr {:.5}, rest mass outside {:.3e}; rest mass {:.5} → {:.5}", first[0], first[1], last[0], last[1], last[4], fl[0][3], fl.last().unwrap()[3]);
    assert!(last[1].is_finite() && last[1] > 1.3 && last[1] < 1.6, "M_irr at the end: {}", last[1]);
    assert!(last[4] < 3e-3, "rest mass outside the horizon {}", last[4]);
}

/// A TOV star from a tabulated EOS through a run file (roadmap 0.10): `[fluid.eos] kind = "tabulated"` with a
/// synthetic table written in the stellarcollapse.org layout; the keys are checked (the table read, densities and
/// temperatures against its range, the polytrope's keys refused alongside, LORENE and the XCTS star refused), one
/// level runs on the cell-centred fluid too, and the run gives finite columns and stays near equilibrium.
#[test]
fn a_table_star_from_a_run_file() {
    use crate::eos::tabulated::{model::IdealModel, synthetic};
    let dir = std::env::temp_dir().join(format!("nr_table_star_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic.h5");
    synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
    let text = format!(
        r#"
format = 2
[grid]
spacing = 0.8
points = 29
[initial_data]
kind = "tov"
rho_c = 1.28e-3
rho_atm = 1e-10
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature = 0.001
atm_temperature = 0.001
[evolution]
t_end = 2.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.4
"#,
        table.display()
    );
    let rf = crate::runfile::parse(&text).unwrap();
    assert!(refined_fluid_run(&rf), "a table runs on the cell-centred fluid, also on one level");
    let eos = rf.initial_data.fluid_eos().unwrap();
    assert!(eos.is_tabulated());
    println!("{}", eos.describe());
    for (bad, want) in [
        (text.replace("rho_c = 1.28e-3", "rho_c = 1.28e-3\nk = 100.0"), "leave k out"),
        (text.replace("rho_atm = 1e-10", "rho_atm = 1e-16"), "below the table's lowest density"),
        (text.replace("rho_c = 1.28e-3", "rho_c = 0.5"), "above the table's highest density"),
        (text.replace("cold_temperature = 0.001", "cold_temperature = 1000.0"), "outside the table"),
        (text.replace("synthetic.h5", "missing.h5"), "missing.h5"),
        (text.replace("kind = \"tabulated\"", "kind = \"sly\""), "only \"tabulated\""),
    ] {
        let e = crate::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    let lorene = text.replace("kind = \"tov\"\nrho_c = 1.28e-3", "kind = \"lorene\"\nfile = \"x.values\"");
    assert!(crate::runfile::parse(&lorene).unwrap_err().contains("not yet"));
    let full = dir.join("full");
    run(&rf, "star", &full, &[], |_| {}).unwrap();
    let o = RunOutput::read(&full.join("star.h5")).unwrap();
    let f = o.series("fluid").unwrap();
    let rho: Vec<f64> = f.rows.iter().map(|r| r[1]).collect();
    println!("table star, one level, Cowling: rho_c(t) = {rho:?}");
    assert!(f.rows.iter().flatten().all(|v| v.is_finite()));
    assert!(rho.iter().all(|r| (r / rho[0] - 1.0).abs() < 0.02), "{rho:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Neutrino leakage through a run file (roadmap 0.10): `[neutrinos] scheme = "leakage"` with a synthetic table (the
/// leakage tests' composition) written in the stellarcollapse.org layout, a star heated by `pressure_factor` on two
/// levels: the keys are checked (scheme, sweeps, processes, the table required, the observer refused without
/// leakage), `check` describes the leakage, the `neutrinos` observer gives luminosities, and a run stopped with a
/// checkpoint and resumed (the optical depths in the checkpoint) equals the run straight through bit for bit.
#[test]
fn leakage_from_a_run_file_stops_and_resumes_bit_for_bit() {
    use crate::eos::tabulated::{model::IdealModel, synthetic};
    let dir = std::env::temp_dir().join(format!("nr_leak_star_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic_leak.h5");
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 41, 21], 1e-3);
    t.set_composition(crate::neutrinos::model_composition);
    t.write_stellarcollapse(&table, 0.0).unwrap();
    let text = format!(
        r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
[initial_data]
kind = "tov"
rho_c = 1.28e-3
rho_atm = 1e-10
pressure_factor = 1.1
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature = 0.001
atm_temperature = 0.001
[neutrinos]
scheme = "leakage"
sweeps = 1
[evolution]
t_end = 1.2
cowling = true
[[observe]]
kind = "fluid"
every = 0.4
[[observe]]
kind = "neutrinos"
every = 0.4
"#,
        table.display()
    );
    let rf = crate::runfile::parse(&text).unwrap();
    assert_eq!(rf.evolution.neutrinos, Some(crate::runfile::NeutrinoSpec::Leakage(crate::neutrinos::Leakage::default())));
    let d = describe(&rf);
    println!("{d}");
    assert!(d.contains("neutrinos: leakage") && d.contains("processes: beta, pair, plasmon, bremsstrahlung"), "{d}");
    for (bad, want) in [
        (text.replace("scheme = \"leakage\"", "scheme = \"m1\""), "unknown key 'sweeps'"),
        (text.replace("scheme = \"leakage\"", "scheme = \"magic\""), "\"leakage\", \"m1\" or \"none\""),
        (text.replace("sweeps = 1", "closure = \"minerbo\""), "unknown key 'closure'"),
        (text.replace("sweeps = 1", "sweeps = 0"), "at least 1"),
        (text.replace("sweeps = 1", "processes = [\"urca\"]"), "'\"urca\"'"),
        (text.replace("sweeps = 1", "foo = 1"), "unknown key 'foo'"),
        (text.replace("[neutrinos]\nscheme = \"leakage\"\nsweeps = 1\n", ""), "needs [neutrinos] scheme = \"leakage\""),
    ] {
        let e = crate::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    let no_table = text.replace(&format!("[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature = 0.001\natm_temperature = 0.001\n", table.display()), "").replace("rho_atm = 1e-10", "rho_atm = 1e-10\nk = 100.0\ngamma = 2.0");
    assert!(crate::runfile::parse(&no_table).unwrap_err().contains("needs a tabulated equation of state"));
    let only_beta = crate::runfile::parse(&text.replace("sweeps = 1", "processes = [\"beta\"]")).unwrap();
    let n = *only_beta.evolution.neutrinos.unwrap().rates();
    assert!(n.beta && !n.pair && !n.plasmon && !n.bremsstrahlung);
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(2), ..Default::default() }, |_| {}).unwrap();
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    for name in ["fluid", "neutrinos"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
    let nu = oa.series("neutrinos").unwrap();
    assert_eq!(nu.columns, ["t", "L_nue", "L_anue", "L_nux", "N_nue", "N_anue", "N_nux", "E_nue", "E_anue", "E_nux"]);
    for r in &nu.rows {
        println!("t = {:.2}: L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV", r[0], r[1], r[2], r[3], r[7], r[8], r[9]);
        assert!(r.iter().all(|v| v.is_finite()) && r[1] > 0.0 && r[3] > 0.0);
    }
    assert!(oa.attr("neutrinos").is_some_and(|s| s.contains("initial optical depths")));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The M1 transport through a run file (roadmap 0.10): `[neutrinos] scheme = "m1"` with the synthetic table, a star
/// heated by `pressure_factor` on two levels: the keys are checked (closure, initial, tolerance, the leakage's keys
/// refused), `check` describes M1, the `neutrinos` observer gives luminosities through two spheres, the `fields`
/// observer writes nu_E and nu_flux_factor, and a run stopped with a checkpoint and resumed (the radiation, χ and the
/// boundary's budget in the checkpoint) equals the run straight through bit for bit.
#[test]
fn m1_from_a_run_file_stops_and_resumes_bit_for_bit() {
    use crate::eos::tabulated::{model::IdealModel, synthetic};
    let dir = std::env::temp_dir().join(format!("nr_m1_star_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("synthetic_m1.h5");
    let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 41, 21], 1e-3);
    t.set_composition(crate::neutrinos::model_composition);
    t.write_stellarcollapse(&table, 0.0).unwrap();
    let text = format!(
        r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
[initial_data]
kind = "tov"
rho_c = 1.28e-3
rho_atm = 1e-10
pressure_factor = 1.1
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature = 0.001
atm_temperature = 0.001
[neutrinos]
scheme = "m1"
initial = "equilibrium"
[evolution]
t_end = 1.2
cowling = true
[[observe]]
kind = "fluid"
every = 0.4
[[observe]]
kind = "neutrinos"
every = 0.4
radii = [6.0, 9.0]
[[observe]]
kind = "fields"
every = 1.2
fields = ["rho", "nu_E", "nu_flux_factor"]
levels = [2]
"#,
        table.display()
    );
    let rf = crate::runfile::parse(&text).unwrap();
    assert_eq!(rf.evolution.neutrinos, Some(crate::runfile::NeutrinoSpec::M1(crate::m1::M1 { initial: crate::m1::Initial::Equilibrium, ..Default::default() })));
    let d = describe(&rf);
    println!("{d}");
    assert!(d.contains("neutrinos: M1 transport") && d.contains("Minerbo closure"), "{d}");
    for (bad, want) in [
        (text.replace("initial = \"equilibrium\"", "sweeps = 2"), "unknown key 'sweeps'"),
        (text.replace("initial = \"equilibrium\"", "initial = \"hot\""), "\"zero\" or \"equilibrium\""),
        (text.replace("initial = \"equilibrium\"", "closure = \"levermore\""), "\"minerbo\" or \"eddington\""),
        (text.replace("initial = \"equilibrium\"", "tolerance = 0.5"), "tolerance must lie"),
        (text.replace("initial = \"equilibrium\"", "opacity_correction = 1"), "true or false"),
    ] {
        let e = crate::runfile::parse(&bad).unwrap_err();
        assert!(e.contains(want), "{e}");
    }
    let edd = crate::runfile::parse(&text.replace("initial = \"equilibrium\"", "closure = \"eddington\"\nopacity_correction = false")).unwrap();
    assert!(matches!(edd.evolution.neutrinos, Some(crate::runfile::NeutrinoSpec::M1(m)) if m.closure == crate::m1::ClosureKind::Eddington && !m.opacity_correction));
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(2), ..Default::default() }, |_| {}).unwrap();
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    for name in ["fluid", "neutrinos"] {
        let (sa, sb) = (oa.series(name).unwrap(), ob.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len());
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
    let nu = oa.series("neutrinos").unwrap();
    assert_eq!(nu.columns.len(), 19);
    assert_eq!(nu.columns[1], "r6_L_nue");
    for r in &nu.rows {
        println!("t = {:.2}: through r = 6: L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV; r = 9: L = {:.3e} {:.3e} {:.3e}", r[0], r[1], r[2], r[3], r[7], r[8], r[9], r[10], r[11], r[12]);
        assert!(r.iter().all(|v| v.is_finite()));
    }
    assert!(nu.rows.last().unwrap()[1] > 0.0);
    // the 3D output holds the radiation
    let h5: Vec<_> = std::fs::read_dir(a.join("star_fields")).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().is_some_and(|x| x == "h5")).collect();
    assert!(!h5.is_empty());
    let bytes = std::fs::read(&h5[0]).unwrap();
    assert!(bytes.windows(4).any(|w| w == b"nu_E"));
    // without M1 the radiation's fields are refused
    let mut no_m1 = rf.clone();
    no_m1.evolution.neutrinos = None;
    no_m1.observe.retain(|o| o.kind != "neutrinos");
    assert!(run(&no_m1, "star", &dir.join("no"), &[], |_| {}).unwrap_err().contains("needs the M1 transport"));
    let _ = std::fs::remove_dir_all(&dir);
}
