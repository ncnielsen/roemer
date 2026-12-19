//! The study's pieces as a `roemer` extension: registration and checks, the initial data's constraints, the
//! observers against the exact pulse and a known horizon, the stop conditions, resuming and the GPU (emulated:
//! `cargo test --release -p numerical-relativity-light --features numerical-relativity-gpu/emulate`).

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runfile::parse_with;
use numerical_relativity::run::runner::{run_with, RunOptions};
use numerical_relativity_light::extension::Light;
use numerical_relativity_light::packet::{density, Packet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn registry() -> Arc<Registry> {
    Arc::new(Registry::with(&[&Light]).unwrap())
}

fn scratch(tag: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("light_{tag}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Run `text` in `dir` (name "run"); the error, if any, and the output.
fn run(text: &str, dir: &Path, opts: RunOptions) -> (Result<(), String>, RunOutput) {
    let reg = registry();
    let rf = parse_with(text, &reg).unwrap();
    let r = run_with(&rf, "run", dir, &[], &opts.registry(reg.clone()), |l| println!("{l}"));
    let out = RunOutput::read(&dir.join("run.h5")).unwrap();
    (r.map_err(String::from), out)
}

fn col(o: &RunOutput, series: &str, c: &str) -> Vec<f64> {
    let s = o.series(series).unwrap_or_else(|| panic!("no series {series}"));
    let k = s.columns.iter().position(|x| x == c).unwrap_or_else(|| panic!("{series}: no column {c} in {:?}", s.columns));
    s.rows.iter().map(|r| r[k]).collect()
}

/// Every series of `a` and `b` equal bit for bit, and the same `result`.
fn same(a: &RunOutput, b: &RunOutput) {
    assert_eq!(a.attr("result"), b.attr("result"));
    let names: Vec<&str> = a.all_series().map(|(n, _)| n).collect();
    assert_eq!(names, b.all_series().map(|(n, _)| n).collect::<Vec<_>>());
    for n in names {
        let (x, y) = (a.series(n).unwrap(), b.series(n).unwrap());
        assert_eq!(x.columns, y.columns, "{n}");
        assert_eq!(x.rows.len(), y.rows.len(), "{n}: rows");
        for (i, (p, q)) in x.rows.iter().zip(&y.rows).enumerate() {
            for (k, (u, v)) in p.iter().zip(q).enumerate() {
                assert!(u.to_bits() == v.to_bits(), "{n} row {i} column {}: {u} ≠ {v}", x.columns[k]);
            }
        }
    }
}

/// A small pulse (σ = 1, r0 = 4) on three boxes of half-width 24, 12, 6.
fn small(points: usize, spacing: f64, amplitude: f64, extra: &str, t_end: f64, observers: &str) -> String {
    format!(
        r#"
format = 2
[grid]
spacing = {spacing}
points = {points}
levels = 3
[initial_data]
kind = "light_pulse"
amplitude = {amplitude}
kappa = 1.0
sigma = 1.0
fine_spacing = 0.25
fine_extent = 12.0
coarse_spacing = 0.5
coarse_extent = 24.0
blend = [8.0, 10.0]
{extra}
[light]
[evolution]
t_end = {t_end}
courant = 0.25
dissipation = 0.1
{observers}
"#
    )
}

#[test]
fn pieces_register_and_files_check() {
    let reg = registry();
    let pieces = reg.pieces_of("light");
    assert!(pieces.iter().any(|p| p.starts_with("initial data kind \"light_pulse\"")), "{pieces:?}");
    assert!(pieces.iter().any(|p| p.starts_with("table [light]")));
    for k in ["light_budget", "light_centre", "trapped", "em_constraints", "negative_lapse"] {
        assert!(pieces.iter().any(|p| p.starts_with(&format!("observer kind \"{k}\""))), "{k}");
    }
    let text = small(25, 2.0, 0.6, "", 1.0, "[[observe]]\nkind = \"em_constraints\"\nevery = 1.0\n");
    let rf = parse_with(&text, &reg).unwrap();
    let d = reg.describe(&rf);
    assert!(d.contains("a light pulse, A = 0.6, κ = 1") && d.contains("blended between r = 8 and 10") && d.contains("Maxwell's equations on every box"), "{d}");
    // the GPU is allowed (both pieces declare it)
    parse_with(&text.replace("courant = 0.25", "courant = 0.25\ndevice = \"gpu\""), &reg).unwrap();
    // the checks of the keys
    let e = parse_with(&text.replace("amplitude = 0.6", ""), &reg).unwrap_err();
    assert!(e.contains("amplitude is required"), "{e}");
    let e = parse_with(&text.replace("kappa = 1.0", "kappa = 1.5"), &reg).unwrap_err();
    assert!(e.contains("κ lies in [−1, 1]"), "{e}");
    let e = parse_with(&text.replace("blend = [8.0, 10.0]", "blend = [8.0, 11.5]"), &reg).unwrap_err();
    assert!(e.contains("four of its points beyond r2"), "{e}");
    let e = parse_with(&text.replace("[light]", "[light]\nkappa = 2.0"), &reg).unwrap_err();
    assert!(e.contains("set cleaning = true"), "{e}");
    let e = parse_with(&text.replace("kappa = 1.0\nsigma", "kapa = 1.0\nsigma"), &reg).unwrap_err();
    assert!(e.contains("did you mean 'kappa'"), "{e}");
    let rf = parse_with(&text.replace("[light]", "[light]\ncleaning = true\nkappa = 2.0"), &reg).unwrap();
    assert!(reg.describe(&rf).contains("divergence cleaning (κ = 2)"));
    // em_constraints needs σ when the data are not a light pulse
    let flat = "format = 2\n[grid]\nspacing = 1.0\npoints = 17\n[initial_data]\nkind = \"flat\"\n[light]\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"em_constraints\"\nevery = 1.0\n";
    let rf = parse_with(flat, &reg).unwrap();
    let e = run_with(&rf, "x", &scratch("flat_sigma"), &[], &RunOptions::default().registry(reg.clone()), |_| {}).unwrap_err();
    assert!(e.contains("sigma: the pulse's length"), "{e}");
    // the pulse without [light]: no field on the boxes
    let rf = parse_with(&text.replace("[light]\n", ""), &reg).unwrap();
    let e = reg.build(&rf).err().unwrap();
    assert!(e.contains("add the table [light]"), "{e}");
    // roemer lists the pieces
    let listing = roemer::cli::extensions_listing(&[&Light], &reg);
    assert!(listing.contains("light: rotating light") && listing.contains("observer kind \"negative_lapse\""), "{listing}");
}

/// The Hamiltonian and momentum constraints of the data on the boxes, over r < 10 on the box of half-width 12.
fn constraints(text: &str) -> (f64, f64) {
    let reg = registry();
    let rf = parse_with(text, &reg).unwrap();
    let tree = reg.build(&rf).unwrap();
    let c = tree.levels[1][0].grid.constraints_in_shell([0.0; 3], 0.0, 10.0);
    (c.hamiltonian_rms, c.momentum_rms)
}

/// S2: the constraint-solved data satisfy the constraints, and the violation falls at fourth order when the solves
/// and the boxes are refined together; the blend costs at most twice the fine solve alone (the plan's acceptance).
#[test]
fn initial_data_satisfy_the_constraints() {
    let a = 0.6;
    let coarse = small(49, 1.0, a, "", 1.0, "").replace("fine_spacing = 0.25", "fine_spacing = 0.5").replace("coarse_spacing = 0.5", "coarse_spacing = 1.0");
    let fine = small(97, 0.5, a, "", 1.0, "");
    let (h1, m1) = constraints(&coarse);
    let (h2, m2) = constraints(&fine);
    println!("H: {h1:.3e} → {h2:.3e} (ratio {:.2}); M: {m1:.3e} → {m2:.3e} (ratio {:.2})", h1 / h2, m1 / m2);
    assert!(h1 / h2 > 8.0 && m1 / m2 > 8.0, "fourth order expected (16), got H {:.2}, M {:.2}", h1 / h2, m1 / m2);
    // the fine solve alone (out to 24, covering every box) against the blend with a coarse solve of the same spacing:
    // the blend itself adds at most a factor two (the plan's acceptance; with the plan's coarser far-field solve the
    // difference of the two solves' discretisations adds to it, measured on the plan's grids in tests/acceptance.rs)
    let alone = fine.replace("fine_extent = 12.0", "fine_extent = 24.0").replace("blend = [8.0, 10.0]", "single_solve = true");
    let (h3, m3) = constraints(&alone);
    let same_spacing = fine.replace("coarse_spacing = 0.5", "coarse_spacing = 0.25");
    let (h4, m4) = constraints(&same_spacing);
    println!("fine solve alone: H {h3:.3e}, M {m3:.3e}; blended, coarse solve at spacing 0.25: H {h4:.3e}, M {m4:.3e} (ratios {:.2}, {:.2}); at 0.5: H {h2:.3e}, M {m2:.3e} (ratios {:.2}, {:.2})", h4 / h3, m4 / m3, h2 / h3, m2 / m3);
    assert!(h4 <= 2.0 * h3 && m4 <= 2.0 * m3);
}

/// The exact energy and J of the flat pulse inside the ball of radius `radius` at time t.
fn exact_inside(p: &Packet, t: f64, radius: f64) -> (f64, f64) {
    let q = numerical_relativity::analysis::sphere::SphereQuadrature::new(1.0, 16);
    let n = 1200;
    let dr = radius / n as f64;
    let (mut e, mut j) = (0.0, 0.0);
    for i in 0..n {
        let r = (i as f64 + 0.5) * dr;
        for node in &q.nodes {
            let x = node.x.map(|v| v * r);
            let (ee, bb) = p.fields(t, x);
            let (rho, s) = density(ee, bb);
            e += node.weight * r * r * dr * rho;
            j += node.weight * r * r * dr * (x[0] * s[1] - x[1] * s[0]);
        }
    }
    (e, j)
}

/// S3: the light budget and the centre against the exact pulse (A = 10⁻³: flat space to 10⁻⁷), through the boxes
/// to t = 8, while the light comes in through r = 5 and 3, focuses and leaves; the budgets close. (Later the pulse,
/// σ = 1, reaches the box of spacing 0.5, which loses some of it: 5.6% of U by t = 10.)
#[test]
fn observers_against_the_exact_pulse() {
    let obs = r#"
[[observe]]
kind = "light_budget"
every = 1.0
radii = [3.0, 5.0]
[[observe]]
kind = "light_centre"
every = 1.0
[[observe]]
kind = "em_constraints"
every = 2.0
radius = 5.0
"#;
    let dir = scratch("exact");
    let (r, o) = run(&small(49, 1.0, 1e-3, "", 8.0, obs), &dir, RunOptions::default());
    r.unwrap();
    let p = Packet { amplitude: 1e-3, omega: 1.0, sigma: 1.0, r0: 4.0, kappa: 1.0 };
    let (u, j) = p.energy_and_spin();
    let t = col(&o, "light_budget", "t");
    let (et, jt) = (col(&o, "light_budget", "E_total"), col(&o, "light_budget", "J_total"));
    println!("U {u:.6e}, J {j:.6e}; E_total {:.6e} → {:.6e}, J_total {:.6e} → {:.6e}", et[0], et[et.len() - 1], jt[0], jt[jt.len() - 1]);
    assert!((et[0] / u - 1.0).abs() < 2e-3 && (jt[0] / j - 1.0).abs() < 2e-3, "the data's energy and J");
    let mut worst = (0.0f64, 0.0f64, 0.0f64);
    for (k, rad) in [3.0, 5.0].into_iter().enumerate() {
        let (ei, ji) = (col(&o, "light_budget", &format!("E_in_{rad}")), col(&o, "light_budget", &format!("J_in_{rad}")));
        let (eo, jo) = (col(&o, "light_budget", &format!("E_out_{rad}")), col(&o, "light_budget", &format!("J_out_{rad}")));
        for i in 0..t.len() {
            let (xe, xj) = exact_inside(&p, t[i], rad);
            let (de, dj) = ((ei[i] - xe) / u, (ji[i] - xj) / j);
            let (ce, cj) = ((ei[i] + eo[i] - ei[0]) / u, (ji[i] + jo[i] - ji[0]) / j);
            if k == 0 || i % 2 == 0 {
                println!("r {rad} t {:4.1}: E_in {:.4e} (exact {xe:.4e}) out {:.4e}; J_in {:.4e} (exact {xj:.4e}) out {:.4e}; closure {ce:+.1e} {cj:+.1e}", t[i], ei[i], eo[i], ji[i], jo[i]);
            }
            if i == 0 {
                // the data themselves: the observer's integrals against the exact ones
                assert!(de.abs() < 2e-3 && dj.abs() < 2e-3, "r {rad} at t = 0: {de:.2e}, {dj:.2e}");
            }
            worst.0 = worst.0.max(de.abs()).max(dj.abs());
            worst.1 = worst.1.max(ce.abs());
            worst.2 = worst.2.max(cj.abs());
        }
    }
    println!("largest error inside the spheres {:.2e} of U or J; budgets close to {:.2e} (E), {:.2e} (J)", worst.0, worst.1, worst.2);
    // later the evolution's own error adds (the pulse, σ = 1, crosses r = 3 on boxes of spacing 0.25: 2.6% at t = 7)
    assert!(worst.0 < 0.03, "inside the spheres against the exact pulse");
    assert!(worst.1 < 0.02 && worst.2 < 0.02, "the budgets");
    // the centre: density and E² − B² against the exact field, the proper time equal to t (α = 1 to 10⁻⁷)
    let tc = col(&o, "light_centre", "t");
    let (rho, inv, tau) = (col(&o, "light_centre", "rho_centre"), col(&o, "light_centre", "e2_minus_b2"), col(&o, "light_centre", "proper_time"));
    let peak = (0..200).map(|i| density(p.fields(i as f64 * 0.05, [0.0; 3]).0, p.fields(i as f64 * 0.05, [0.0; 3]).1).0).fold(0.0, f64::max);
    let mut worst_centre = 0.0f64;
    for i in 0..tc.len() {
        let (e, b) = p.fields(tc[i], [0.0; 3]);
        let (xr, xi) = (density(e, b).0, (0..3).map(|k| e[k] * e[k] - b[k] * b[k]).sum::<f64>());
        println!("t {:4.1}: ρ {:.4e} (exact {xr:.4e}), E² − B² {:.4e} (exact {xi:.4e}), τ {:.9}", tc[i], rho[i], inv[i], tau[i]);
        if i == 0 {
            // the data: the observer's values against the exact field (ψ⁻⁸ ≈ 1 − 10⁻⁶)
            assert!((rho[i] - xr).abs() < 1e-4 * xr && (inv[i] - xi).abs() < 1e-4 * xi.abs());
        }
        // later the evolution's own error at the focus adds (5% of ρ at t = 3 on boxes of spacing 0.25 for σ = 1)
        worst_centre = worst_centre.max((rho[i] - xr).abs() / peak).max((inv[i] - xi).abs() / (8.0 * std::f64::consts::PI * peak));
        // α = 1 to the pulse's weak gravity (A = 10⁻³)
        assert!((tau[i] - tc[i]).abs() < 1e-5 * tc[i].max(1.0));
    }
    println!("at the centre, ρ and E² − B² against the exact field: largest error {worst_centre:.2e} of the peak");
    assert!(worst_centre < 0.25);
    let rmax = col(&o, "light_centre", "rho_max");
    let amin = col(&o, "light_centre", "alpha_min");
    println!("largest ρ {rmax:?}; smallest α {amin:?}");
    assert!(rmax.iter().zip(&rho).all(|(m, c)| *m >= *c) && amin.iter().all(|a| (a - 1.0).abs() < 1e-4));
    // the field's constraints (r < 5, the box of spacing 0.25), the plan's measure
    let rel = col(&o, "em_constraints", "relative");
    println!("div E, div B relative to |E|/σ: {rel:?}");
    assert!(rel.iter().all(|r| r.is_finite() && *r < 0.1));
    assert!(o.attr("light_pulse").is_some_and(|a| a.contains("U = ") && a.contains("M = ")), "{:?}", o.attr("light_pulse"));
}

const BL: &str = r#"
format = 2
[grid]
spacing = 0.4
points = 41
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 2.0
position = [0.01, 0.013, 0.007]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.1
"#;

/// S3: the direct test finds the horizon of a Brill–Lindquist hole of mass 2 (r = 1), as the prototype's test.
#[test]
fn trapped_finds_a_known_horizon() {
    let text = format!("{BL}[[observe]]\nkind = \"trapped\"\nevery = 1.0\nrho_max = 3.0\n");
    let (r, o) = run(&text, &scratch("trapped"), RunOptions::default());
    r.unwrap();
    let (rt, rm) = (col(&o, "trapped", "r_trapped")[0], col(&o, "trapped", "r_mean_negative")[0]);
    println!("trapped spheres out to {rt}, mean expansion negative out to {rm}");
    assert!((0.9..1.05).contains(&rm) && rt > 0.5 && rt <= rm);
    assert_eq!(col(&o, "trapped", "level")[0], 3.0);
}

/// S5: a lapse below the limit outside every horizon ends the run cleanly, with the reason recorded and the
/// output written; inside a trapped sphere it does not.
#[test]
fn negative_lapse_stops_the_run() {
    // flat space (a weak pulse), with the limit above the lapse: stops at t = 0
    let obs = "[[observe]]\nkind = \"light_centre\"\nevery = 0.5\n[[observe]]\nkind = \"negative_lapse\"\nevery = 1.0\nbelow = 1.5\n";
    let dir = scratch("stop_flat");
    let (r, o) = run(&small(25, 2.0, 1e-3, "", 2.0, obs), &dir, RunOptions::default());
    r.unwrap();
    let res = o.attr("result").unwrap();
    println!("{res}");
    assert!(res.starts_with("stopped at t = 0: the lapse is 1.000000") && res.contains("outside every horizon found (none yet)"), "{res}");
    assert_eq!(col(&o, "light_centre", "t"), [0.0]);
    assert!(!dir.join("checkpoints/run.ckpt").exists());
    // a hole of mass 2 with the pre-collapsed lapse ψ⁻²: α < 0.2 only inside r ≈ 0.81, enclosed by trapped spheres
    let bl = |below: f64| format!("{}[[observe]]\nkind = \"negative_lapse\"\nevery = 0.4\nbelow = {below}\n", BL.replace("t_end = 0.0", "t_end = 0.4"));
    let (r, o) = run(&bl(0.2), &scratch("stop_bl_inside"), RunOptions::default());
    r.unwrap();
    assert!(o.attr("result").unwrap().starts_with("completed"), "{:?}", o.attr("result"));
    let amin = col(&o, "negative_lapse", "alpha_min");
    assert!(amin[0] < 0.2, "{amin:?}");
    // α < 0.45 reaches r ≈ 2: outside the horizon
    let (r, o) = run(&bl(0.45), &scratch("stop_bl_outside"), RunOptions::default());
    r.unwrap();
    let res = o.attr("result").unwrap();
    println!("{res}");
    assert!(res.starts_with("stopped at t = 0: the lapse is"), "{res}");
    // and the divergence watch can end a run too
    let obs = "[[observe]]\nkind = \"em_constraints\"\nevery = 1.0\nlimit = 1e-14\nstop = true\n";
    let (r, o) = run(&small(25, 2.0, 1e-3, "", 2.0, obs), &scratch("stop_em"), RunOptions::default());
    r.unwrap();
    let res = o.attr("result").unwrap();
    assert!(res.starts_with("stopped at t = 0: max(|div E|, |div B|) = ") && res.contains("exceeds the limit 1e-14"), "{res}");
    assert!(o.attr("em_constraints").is_some());
}

const ALL_OBSERVERS: &str = r#"
[[observe]]
kind = "light_budget"
every = 0.5
radii = [3.0, 5.0]
n_theta = 8
[[observe]]
kind = "light_centre"
every = 0.5
[[observe]]
kind = "trapped"
every = 1.0
[[observe]]
kind = "em_constraints"
every = 0.5
[[observe]]
kind = "negative_lapse"
every = 0.5
"#;

/// S6 for these runs: a run stopped with a checkpoint and resumed equals the straight run bit for bit (the
/// observers' accumulated fluxes and proper time included), with plain Maxwell and with cleaning.
#[test]
fn resumed_runs_equal_straight_ones() {
    for (tag, extra) in [("plain", "[light]"), ("cleaning", "[light]\ncleaning = true\nkappa = 1.0")] {
        let text = small(25, 2.0, 0.3, "", 4.0, ALL_OBSERVERS).replace("[light]", extra);
        let (r, straight) = run(&text, &scratch(&format!("straight_{tag}")), RunOptions::default());
        r.unwrap();
        let dir = scratch(&format!("resumed_{tag}"));
        let reg = registry();
        let rf = parse_with(&text, &reg).unwrap();
        run_with(&rf, "run", &dir, &[], &RunOptions::default().stop_after_steps(Some(3)).registry(reg.clone()), |_| {}).unwrap();
        assert!(dir.join("checkpoints/run.ckpt").exists());
        let (r, resumed) = run(&text, &dir, RunOptions::default());
        r.unwrap();
        same(&straight, &resumed);
        assert!(resumed.attr("resumed_by").is_some());
        println!("{tag}: resumed after 3 steps, equal bit for bit ({} rows of light_budget)", resumed.series("light_budget").unwrap().rows.len());
    }
}

/// S1/S2/S3 on the GPU: the same run on the device equals the processor's bit for bit (emulated without a card),
/// plain and with cleaning; the constraint solve's Poisson iterations on the GPU equal "cg" on the processor.
#[test]
fn gpu_equals_processor() {
    if !numerical_relativity_gpu::gpu_available() {
        println!("no GPU device (and no --features numerical-relativity-gpu/emulate): skipped");
        return;
    }
    for (tag, extra) in [("plain", "[light]"), ("cleaning", "[light]\ncleaning = true\nkappa = 1.0")] {
        let text = small(25, 2.0, 0.3, "solver = \"cg\"", 3.0, ALL_OBSERVERS).replace("[light]", extra);
        let (r, cpu) = run(&text, &scratch(&format!("cpu_{tag}")), RunOptions::default());
        r.unwrap();
        let gpu_text = text.replace("solver = \"cg\"", "solver = \"gpu\"").replace("courant = 0.25", "courant = 0.25\ndevice = \"gpu\"");
        let (r, gpu) = run(&gpu_text, &scratch(&format!("gpu_{tag}")), numerical_relativity_gpu::gpu_options());
        r.unwrap();
        same(&cpu, &gpu);
        println!("{tag}: the GPU run equals the processor's bit for bit");
    }
}

/// The measure of S4 as it was before the Author's decision of 18 Dec 2026: every box from the finest level whose
/// box holds the ball inward, each over the whole ball (a point counted on every box that holds it).
fn measure_holding_the_ball(r: &numerical_relativity::mesh::refinement_tree::RefinedTree, radius: f64) -> f64 {
    use numerical_relativity::fields::maxwell::em_constraints;
    let holds = |n: &numerical_relativity::mesh::refinement_tree::Node| (0..3).all(|a| n.origin[a].abs() + radius <= n.half_width() - 2.0 * n.grid.h());
    let l0 = (0..r.levels.len()).rev().find(|&l| r.levels[l].iter().any(holds)).unwrap_or(0);
    let (mut d, mut e) = (0.0f64, 0.0f64);
    for n in r.levels[l0..].iter().flatten() {
        let c = em_constraints(&n.grid, n.origin.map(|o| -o), radius);
        d = d.max(c.div_e_max).max(c.div_b_max);
        e = e.max(c.e_max);
    }
    d / e
}

/// S4 on the finest box at each point (the Author's decision of 18 Dec 2026): on the exact data (A = 10⁻³, t = 0:
/// √γE^i = Ē^i, divergence-free, so the measure is the divergence's own stencil error) the measure falls at fourth
/// order with the boxes' spacings, and below the old measure, which a coarser box's stencil error sets where the
/// finer box resolves the field; every point of the ball is counted once.
#[test]
fn em_measure_on_the_finest_box() {
    use numerical_relativity_light::observers::EmWatch;
    let reg = registry();
    // the ball reaches beyond the finest box (half-width 6) into the next (half-width 12), where the pulse's outer
    // flank lies (r0 = 4, σ = 1)
    let radius = 8.0;
    let mut rows = Vec::new();
    for (points, spacing) in [(49, 1.0), (97, 0.5)] {
        let text = small(points, spacing, 1e-3, "", 1.0, "");
        let tree = reg.build(&parse_with(&text, &reg).unwrap()).unwrap();
        let (c, l0) = EmWatch::measure(&tree, [0.0; 3], radius);
        let new = c.relative_to(1.0);
        let old = measure_holding_the_ball(&tree, radius);
        // every grid point of the ball (but the boxes' two outer layers, and the finer boxes' second layer, which
        // no box measures) once: at most the points of the ball on the boxes that hold it, and more than the finest
        // box's alone
        let h = tree.levels.last().unwrap()[0].grid.h();
        let finest = numerical_relativity::fields::maxwell::em_constraints(&tree.levels.last().unwrap()[0].grid, [0.0; 3], radius).points;
        let total: usize = tree.levels.iter().flatten().map(|n| numerical_relativity::fields::maxwell::em_constraints(&n.grid, n.origin.map(|o| -o), radius).points).sum();
        println!("finest spacing {h}: measure on the finest box {new:.3e} (coarsest level counted {}), holding the ball {old:.3e}; {} points (finest box {finest}, all boxes {total})", l0 + 1, c.points);
        assert!(new <= old && c.points > finest && c.points < total);
        rows.push(new);
    }
    println!("ratio {:.1} (fourth order: 16)", rows[0] / rows[1]);
    assert!(rows[0] / rows[1] > 10.0, "{rows:?}");
}
