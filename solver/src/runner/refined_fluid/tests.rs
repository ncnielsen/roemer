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

/// A refined star (two levels, coupled to Z4c, the finer box following it): the run file of test 5.
const REFINED_STAR: &str = r#"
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
"#;

fn same_series(a: &RunOutput, b: &RunOutput, names: &[&str]) {
    for name in names {
        let (sa, sb) = (a.series(name).unwrap(), b.series(name).unwrap());
        assert_eq!(sa.rows.len(), sb.rows.len(), "{name}");
        for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
            assert!(ra.iter().zip(rb).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: {ra:?} vs {rb:?}");
        }
    }
}

/// Roadmap 0.10: a refined run with the magnetic field turned on and B = 0 (`[fluid] mhd = true` without an
/// amplitude) gives the output of the hydrodynamic run bit for bit (the field's code paths reduce to the
/// hydrodynamic operations: the run of test 5, coupled to Z4c, its box following the star).
#[test]
fn a_zero_magnetic_field_reproduces_the_refined_run_bit_for_bit() {
    let base = std::env::temp_dir().join(format!("nr_mhd_zero_{}", std::process::id()));
    let hydro = crate::runfile::parse(REFINED_STAR).unwrap();
    let mhd = crate::runfile::parse(&format!("{REFINED_STAR}[fluid]\nmhd = true\n[[observe]]\nkind = \"magnetic\"\nevery = 0.5\n")).unwrap();
    assert!(describe(&mhd).contains("magnetic field (ideal GRMHD"), "{}", describe(&mhd));
    run(&hydro, "star", &base.join("hydro"), &[], |_| {}).unwrap();
    run(&mhd, "star", &base.join("mhd"), &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&base.join("hydro/star.h5")).unwrap(), RunOutput::read(&base.join("mhd/star.h5")).unwrap());
    same_series(&oa, &ob, &["fluid", "constraints"]);
    let m = ob.series("magnetic").unwrap();
    assert_eq!(m.columns, ["t", "E_mag", "divB_max", "divB_L2", "B_max"]);
    assert!(m.rows.iter().all(|r| r[1] == 0.0 && r[2] == 0.0 && r[4] == 0.0));
    std::fs::remove_dir_all(&base).ok();
}

/// Roadmap 0.10: a magnetised star from a run file (the poloidal field of IllinoisGRMHD's tests, n_s = 1, P_cut 4%,
/// max |B| = 10⁻⁴ ≈ 8 × 10¹⁵ G, on the refined star of test 5): the `magnetic` observer's ∇·B stays at round-off
/// against |B|/h, the magnetic energy changes little in this short run, and a run stopped with a checkpoint and
/// resumed equals the run straight through bit for bit (the magnetic state is in the checkpoint).
#[test]
fn a_magnetised_star_from_a_run_file() {
    let text = format!("{REFINED_STAR}[fluid]\nmhd = true\nb_max = 1e-4\nn_s = 1\np_cut = 0.04\n[[observe]]\nkind = \"magnetic\"\nevery = 0.25\n");
    let rf = crate::runfile::parse(&text).unwrap();
    println!("{}", describe(&rf));
    let base = std::env::temp_dir().join(format!("nr_mhd_star_{}", std::process::id()));
    let (a, b) = (base.join("straight"), base.join("resumed"));
    run(&rf, "star", &a, &[], |_| {}).unwrap();
    run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
    run(&rf, "star", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (RunOutput::read(&a.join("star.h5")).unwrap(), RunOutput::read(&b.join("star.h5")).unwrap());
    same_series(&oa, &ob, &["fluid", "constraints", "magnetic"]);
    let m = &oa.series("magnetic").unwrap().rows;
    for r in m {
        println!("t = {}: E_mag {:.6e}, max|div B| {:.2e}, L2 {:.2e}, max|B| {:.4e}", r[0], r[1], r[2], r[3], r[4]);
    }
    let (first, last) = (&m[0], m.last().unwrap());
    assert!((first[4] / 1e-4 - 1.0).abs() < 1e-12, "{}", first[4]);
    // the finest spacing is 0.5: |B̃|/h ≈ 2 × 10⁻⁴
    assert!(m.iter().all(|r| r[2] < 1e-15), "div B");
    assert!((last[1] / first[1] - 1.0).abs() < 0.05, "E_mag {} → {}", first[1], last[1]);
    std::fs::remove_dir_all(&base).ok();
}
