const MARGIN: usize = 6; // mesh/refinement.rs RESTRICT_MARGIN
// initial-data probes 3: readers, TOV, moving stars, XCTS, cost and constraint of the two puncture solvers
use numerical_relativity::hydro::eos::{Eos, GammaLaw, PiecewisePolytrope};
use numerical_relativity::hydro::fluid3d::Tov;
use numerical_relativity::hydro::fluid_tree::stars::{superposed, MovingStar};
use numerical_relativity::initial_data::fuka::RawFuka;
use numerical_relativity::initial_data::lorene::{write_points, write_points_in, LoreneData, RawValues};
use numerical_relativity::initial_data::punctures::{BowenYork, BowenYorkData, InitialLapse};
use numerical_relativity::initial_data::two_punctures::{SpectralResolution, TwoPunctures};
use numerical_relativity::initial_data::xcts::{solve as xsolve, TovMatter, XctsGrid, XctsOptions, XctsProblem};
use numerical_relativity::run::runfile::{parse, InitialDataSpec};
use numerical_relativity::run::runner;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::f64::consts::PI;
use std::path::{Path, PathBuf};
type V = [f64; 3];
fn dist(a: V, b: V) -> f64 { ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt() }
/// processor time of this process in seconds
fn cpu() -> f64 {
    let s = std::fs::read_to_string("/proc/self/stat").unwrap();
    let f: Vec<&str> = s[s.rfind(')').unwrap() + 2..].split(' ').collect();
    (f[11].parse::<f64>().unwrap() + f[12].parse::<f64>().unwrap()) / 100.0
}
fn show<T, E: std::fmt::Display>(r: std::thread::Result<Result<T, E>>, ok: impl Fn(&T) -> String) -> String {
    match r { Err(_) => "PANIC".into(), Ok(Err(e)) => { let e = e.to_string(); format!("refused: {}", e.rsplit("values: ").next().unwrap().chars().take(150).collect::<String>()) } Ok(Ok(v)) => format!("ACCEPTED {}", ok(&v)) }
}
fn guarded<T>(f: impl FnOnce() -> T) -> std::thread::Result<T> { std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) }

// ---------------------------------------------------------------- readers
fn read_probe(dir: &Path) {
    std::panic::set_hook(Box::new(|_| {}));
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let (n, h) = (13usize, 1.5);
    let pts: Vec<V> = (0..n * n * n).map(|p| [p / (n * n), (p / n) % n, p % n].map(|i| (i as f64 - 6.0) * h)).collect();
    let (pf, vf) = (dir.join("a.points"), dir.join("a.values"));
    write_points(&pf, &pts).unwrap();
    let make = || RawValues::synthetic_tov(&pf, &tov).unwrap();
    let load = |v: &Path| guarded(|| LoreneData::read(v).and_then(|d| { let e = d.eos().map_err(numerical_relativity::Error::initial_data)?; Ok((d, e)) }));
    let info = |d: &(LoreneData, Eos)| format!("({} points; omega {:.3e}, M_ADM {}, separation {}, M_b {:?})", d.0.len(), d.0.info.omega, d.0.info.adm_mass, d.0.info.separation, d.0.info.baryon_masses);
    make().write(&vf).unwrap();
    println!("== LORENE reader ({} points)", pts.len());
    println!("intact: {}", show(load(&vf), info));
    let bytes = std::fs::read(&vf).unwrap();
    let mut bad = 0; let mut tried = 0;
    for k in 0..=200 { let len = (bytes.len() - 1) * k / 200; std::fs::write(&vf, &bytes[..len]).unwrap(); tried += 1; if !matches!(load(&vf), Ok(Err(_))) { bad += 1; println!("cut at {len} of {}: {}", bytes.len(), show(load(&vf), info)); } }
    println!("cut at {tried} lengths: {bad} not refused");
    for (name, c) in [("count + 1", pts.len() as u64 + 1), ("count - 1", pts.len() as u64 - 1), ("count 2^60", 1 << 60), ("count 2^64-1", u64::MAX), ("count 2^61 + n", (1 << 61) + pts.len() as u64)] {
        let mut b = bytes.clone(); b[8..16].copy_from_slice(&c.to_le_bytes()); std::fs::write(&vf, &b).unwrap(); println!("{name}: {}", show(load(&vf), info));
    }
    let mut b = bytes.clone(); for c in b[8..].chunks_exact_mut(8) { c.reverse(); } std::fs::write(&vf, &b).unwrap(); println!("other byte order: {}", show(load(&vf), info));
    let names = ["gamma1", "kappa1", "gamma2", "kappa2", "omega", "dist", "dist_mass", "mass1_b", "mass2_b", "mass_adm", "angu_mom", "rad1_x_comp"];
    for (i, nm) in names.iter().enumerate() { let mut r = make(); r.scalars[i] = f64::NAN; r.write(&vf).unwrap(); println!("header {nm} = NaN: {}", show(load(&vf), info)); }
    let vac = make().arrays[19].iter().position(|r| *r == 0.0).unwrap(); let mat = make().arrays[19].iter().position(|r| *r > 0.0).unwrap();
    for (what, a, p, v) in [("lapse NaN at one vacuum point", 3, vac, f64::NAN), ("U^x NaN at one vacuum point", 21, vac, f64::NAN), ("U^x = 1.5 at one vacuum point (rho = 0)", 21, vac, 1.5), ("U^x = 1.5 at one matter point", 21, mat, 1.5), ("energy x 1.01 at one matter point", 20, mat, make().arrays[20][mat] * 1.01), ("K_xx = 1e6 at one vacuum point", 13, vac, 1e6), ("density -1 at one point", 19, vac, -1.0)] {
        let mut r = make(); r.arrays[a][p] = v; r.write(&vf).unwrap(); println!("{what}: {}", show(load(&vf), info));
    }
    // whole columns in other units
    for (what, a, f) in [("density in g/cm^3 (x 1e-3)", 19..20, 1e-3), ("coordinates in m (x 1000)", 0..3, 1e3), ("K_ij in 1/M_sun (x 1.4767)", 13..19, 1.4767), ("shift with the usual sign", 4..7, -1.0)] {
        let mut r = make(); for c in a { for v in r.arrays[c].iter_mut() { *v *= f; } } r.write(&vf).unwrap();
        println!("{what}: {}", show(guarded(|| LoreneData::read(&vf).and_then(|d| { let e = d.eos().map_err(numerical_relativity::Error::initial_data)?; d.check_covers(pts.iter().copied()).map_err(numerical_relativity::Error::initial_data)?; Ok((d, e)) })), info));
    }
    // look-up keys: coordinates whose 1e6-fold is a half-integer
    let key = |c: f64| (c * 1e6).round() as i64; // lorene.rs:136
    let km_l = 1.4766870569; let _ = km_l;
    let units = [("LORENE", numerical_relativity::initial_data::lorene::units::length_km()), ("FUKA", numerical_relativity::initial_data::fuka::km_per_unit())];
    for (nm, km) in units {
        let (mut layouts, mut fails) = (0, vec![]);
        for h0 in [1.5, 2.0, 2.4, 3.0, 4.0, 4.5, 5.0, 6.0, 7.5, 8.0, 9.0, 10.0, 12.0, 15.0, 16.0, 18.0, 20.0, 24.0] { for levels in 1..=9u32 {
            layouts += 1; let h = h0 / 2f64.powi(levels as i32 - 1);
            // vertices and cell centres of the finest box (57 points a side) about the origin
            let lost = (-28..=28).map(|i| i as f64 * h).chain((-28..28).map(|i| (i as f64 + 0.5) * h)).filter(|c| key((c * km) / km) != key(*c)).count();
            if lost > 0 { fails.push(format!("{h0}/{levels} ({lost} of 113)")); }
        } }
        println!("{nm} keys: {} of {layouts} layouts (coarsest spacing/levels) lose coordinates of the finest box: {}", fails.len(), fails.join(", "));
    }
    // the same through the reader, for the first such layout: spacing 9 with 7 levels has cell centres at odd multiples of 9/128
    for h in [9.0 / 64.0, 6.0 / 128.0, 0.375] {
        let pts: Vec<V> = numerical_relativity::initial_data::lorene::cell_centres(14, h, [0.0; 3]).collect();
        write_points(&pf, &pts).unwrap(); RawValues::synthetic_tov(&pf, &tov).unwrap().write(&vf).unwrap();
        println!("cell centres of a box of 14^3 cells of {h}, written, evaluated and read back: {}", match LoreneData::read(&vf) { Err(e) => format!("refused: {e}"), Ok(d) => match d.check_covers(pts.iter().copied()) { Ok(()) => "covered".into(), Err(e) => format!("REFUSED: {}", e.chars().take(170).collect::<String>()) } });
    }
    println!("== FUKA reader");
    let eos = Eos::GammaLaw(GammaLaw { gamma: 2.0 });
    let stars = [MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [-12.0, 0.0, 0.0], velocity: [0.0; 3] }, MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [12.0, 0.0, 0.0], velocity: [0.0; 3] }];
    let pts: Vec<V> = (0..n * n * n).map(|p| [p / (n * n), (p / n) % n, p % n].map(|i| (i as f64 - 6.0) * 3.0)).collect();
    write_points_in(&pf, &pts, numerical_relativity::initial_data::fuka::km_per_unit()).unwrap();
    let make = || RawFuka::synthetic_binary(&pf, &stars, &eos, "Cold_PWPoly").unwrap();
    let load = |v: &Path| guarded(|| LoreneData::read(v));
    let info = |d: &LoreneData| format!("({} points, M_ADM {}, lam-1 {:.2e}, rho_r-1 {:.2e}, mass_r-1 {:.2e}; rho_r*lam^2-1 {:.2e})", d.len(), d.info.adm_mass, d.info.fuka.as_ref().unwrap().unit_ratios[0] - 1.0, d.info.fuka.as_ref().unwrap().unit_ratios[1] - 1.0, d.info.fuka.as_ref().unwrap().unit_ratios[2] - 1.0, d.info.fuka.as_ref().unwrap().unit_ratios[1] * d.info.fuka.as_ref().unwrap().unit_ratios[0].powi(2) - 1.0);
    make().write(&vf).unwrap(); println!("intact: {}", show(load(&vf), info));
    let bytes = std::fs::read(&vf).unwrap(); let mut bad = 0;
    for k in 0..=200 { std::fs::write(&vf, &bytes[..(bytes.len() - 1) * k / 200]).unwrap(); if !matches!(load(&vf), Ok(Err(_))) { bad += 1; } }
    println!("cut at 201 lengths: {bad} not refused");
    for c in [1u64 << 60, u64::MAX, pts.len() as u64 + 1] { let mut b = bytes.clone(); b[8..16].copy_from_slice(&c.to_le_bytes()); std::fs::write(&vf, &b).unwrap(); println!("count {c}: {}", show(load(&vf), info)); }
    let r0 = make(); let vac = r0.arrays[19].iter().position(|r| *r == 0.0).unwrap();
    for (what, a, v) in [("v^x NaN at one vacuum point", 22, f64::NAN), ("v^x = 1.5 at one vacuum point", 22, 1.5), ("lapse NaN", 3, f64::NAN)] { let mut r = make(); r.arrays[a][vac] = v; r.write(&vf).unwrap(); println!("{what}: {}", show(load(&vf), info)); }
    for i in [0usize, 1, 4, 6, 10] { let mut r = make(); r.scalars[i] = f64::NAN; r.write(&vf).unwrap(); println!("header scalar {i} = NaN: {}", show(load(&vf), info)); }
}

// ---------------------------------------------------------------- TOV
fn tov_probe() {
    println!("== TOV: K Gamma rho_c | M R R_iso M0 | alpha_c psi4_c | steps, CPU s");
    for (k, g, rc) in [(100.0, 2.0, 1.28e-3), (100.0, 2.0, 3.182e-3), (100.0, 2.0, 7.993e-3), (100.0, 2.0, 1e-5), (30000.0, 2.75, 9e-4), (4.5, 5.0 / 3.0, 1e-3), (0.6, 4.0 / 3.0, 1e-6)] {
        let t = cpu(); let s = Tov::solve(k, g, rc); let dt = cpu() - t;
        let ((m, _, a, _), _) = s.at([0.0; 3]);
        println!("{k} {g:.10} {rc:e} | {:.9} {:.7} {:.7} {:.9} | {a:.9} {:.9} | {:.0} {dt:.2}", s.mass, s.radius, s.radius_isotropic, s.rest_mass, m[0], s.radius / 1e-4);
    }
}

// ---------------------------------------------------------------- moving and superposed stars
/// Hamiltonian and momentum constraint (vacuum form) at x from a small patch of spacing d
fn patch(adm: &(dyn Fn(V) -> ([f64; 6], [f64; 6], f64, V) + Sync), x: V, d: f64) -> (f64, f64) {
    let n = 13; let mut g = Z4cGrid::new(n, d, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|y| adm([x[0] + y[0], x[1] + y[1], x[2] + y[2]]));
    let (h, m) = g.constraint_fields(None); let c = (6 * n + 6) * n + 6; (h[c], m[c])
}
fn lower(g: &[f64; 6], v: V) -> V { [g[0] * v[0] + g[1] * v[1] + g[2] * v[2], g[1] * v[0] + g[3] * v[1] + g[4] * v[2], g[2] * v[0] + g[4] * v[1] + g[5] * v[2]] }
fn det(g: &[f64; 6]) -> f64 { g[0] * (g[3] * g[5] - g[4] * g[4]) - g[1] * (g[1] * g[5] - g[4] * g[2]) + g[2] * (g[1] * g[4] - g[3] * g[2]) }
/// (E, W) of a Gamma = 2 fluid
fn energy(g: &[f64; 6], q: &[f64; 5]) -> (f64, f64) { let v = [q[1], q[2], q[3]]; let vl = lower(g, v); let w2 = 1.0 / (1.0 - (v[0] * vl[0] + v[1] * vl[1] + v[2] * vl[2])); let rhoh = q[0] + 2.0 * q[4]; (rhoh * w2 - q[4], w2.sqrt()) }
fn stars_probe() {
    let star = |x: V, v: V| MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: x, velocity: v };
    let v = [0.18, 0.24, 0.0]; let s = star([0.0; 3], v); let m = s.tov.mass; let gam = 1.0 / (1.0f64 - 0.09).sqrt();
    println!("== one boosted star, v = 0.3: E and P on spheres against gamma M = {:.6}, gamma M v = {:.6}", gam * m, gam * m * 0.3);
    for r in [50.0, 100.0, 200.0, 400.0] {
        let (nt, np) = (24, 48); let (mut e, mut p) = (0.0, [0.0; 3]);
        for i in 0..nt { // midpoint in cos theta with Simpson-free Gauss weights from sin rule (Clenshaw at equal cos spacing is enough at this accuracy)
            let z = -1.0 + (i as f64 + 0.5) * 2.0 / nt as f64; let st = (1.0 - z * z).sqrt();
            for j in 0..np {
                let ph = 2.0 * PI * j as f64 / np as f64; let n = [st * ph.cos(), st * ph.sin(), z]; let x = n.map(|c| c * r); let w = r * r * 2.0 / nt as f64 * 2.0 * PI / np as f64;
                let ((g, k, _, _), _) = s.at(x); let _ = g; let tr = k[0] + k[3] + k[5];
                let kk = [[k[0], k[1], k[2]], [k[1], k[3], k[4]], [k[2], k[4], k[5]]];
                for a in 0..3 { for b in 0..3 { p[a] += w / (8.0 * PI) * (kk[a][b] - if a == b { tr } else { 0.0 }) * n[b]; } }
                let d = 0.05; let gd = |ax: usize| { let mut a = x; a[ax] += d; let mut b = x; b[ax] -= d; let (ga, gb) = (s.at(a).0.0, s.at(b).0.0); std::array::from_fn::<f64, 6, _>(|c| (ga[c] - gb[c]) / (2.0 * d)) };
                let dg = [gd(0), gd(1), gd(2)]; let sy = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
                for a in 0..3 { let mut t = 0.0; for b in 0..3 { t += dg[b][sy[a][b]] - dg[a][sy[b][b]]; } e += w / (16.0 * PI) * t * n[a]; }
            }
        }
        println!("   R = {r}: E = {e:.6}, |P| = {:.6}, direction ({:.4}, {:.4}, {:.1e})", (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt(), p[0] / v[0] * 0.3 / (gam * m * 0.3), p[1] / v[1] * 0.3 / (gam * m * 0.3), p[2]);
    }
    println!("   constraints at a point inside and one outside, patch spacing d: H - 16 pi E (relative to 16 pi E inside, absolute outside), |M - 8 pi S| relative");
    for x in [[2.0, 1.0, 1.5], [12.0, -5.0, 4.0]] { for d in [0.4, 0.2, 0.1] {
        let (h, mm) = patch(&|y| s.at(y).0, x, d); let ((g, ..), q) = s.at(x); let (e, w) = energy(&g, &q); let vl = lower(&g, [q[1], q[2], q[3]]); let sm = (q[0] + 2.0 * q[4]) * w * w; let src = 8.0 * PI * sm * (vl[0] * q[1] + vl[1] * q[2] + vl[2] * q[3]).max(0.0).sqrt();
        if q[0] > 0.0 { println!("   {x:?} d = {d}: H/(16 pi E) - 1 = {:.2e}; |M|/(8 pi |S|) - 1 = {:.2e}", h / (16.0 * PI * e) - 1.0, mm / src - 1.0); } else { println!("   {x:?} d = {d}: H = {h:.2e}, |M| = {mm:.2e}"); }
    } }
    println!("== two superposed stars (M = {m:.4} each) at rest: rest mass of one star against alone, and the constraint at its centre");
    let rest = |ss: &[MovingStar], c: V| { let h = 0.4; let n = 24i32; let mut s = 0.0; for i in -n..n { for j in -n..n { for k in -n..n { let x = [c[0] + (i as f64 + 0.5) * h, c[1] + (j as f64 + 0.5) * h, c[2] + (k as f64 + 0.5) * h]; if dist(x, c) > 9.0 { continue; } let ((g, ..), q) = superposed(ss, x); if q[0] > 0.0 { s += q[0] * energy(&g, &q).1 * det(&g).sqrt() * h * h * h; } } } } s };
    let alone = rest(&[star([0.0; 3], [0.0; 3])], [0.0; 3]);
    println!("   alone: {alone:.5} (Tov::rest_mass {:.5})", s.tov.rest_mass);
    for d in [20.0, 30.47, 40.0, 60.0, 100.0] {
        let ss = [star([0.0; 3], [0.0; 3]), star([d, 0.0, 0.0], [0.0; 3])]; let r = rest(&ss, [0.0; 3]);
        let (h, _) = patch(&|y| superposed(&ss, y).0, [0.0; 3], 0.2); let ((g, ..), q) = superposed(&ss, [0.0; 3]); let e = energy(&g, &q).0;
        println!("   d = {d}: rest mass {:+.2} %, H/(16 pi E) - 1 at the centre {:+.3}, M/d = {:.3}", 100.0 * (r / alone - 1.0), h / (16.0 * PI * e) - 1.0, m / d);
    }
}

// ---------------------------------------------------------------- XCTS
fn xcts_probe() {
    println!("== XCTS star: psi at the centre against the TOV star that is its source");
    let apr = PiecewisePolytrope::builtin("apr4").unwrap();
    let cases: Vec<(&str, Tov, Vec<(usize, f64)>)> = vec![
        ("G2 K100 rho_c 1.28e-3", Tov::solve(100.0, 2.0, 1.28e-3), vec![(33, 0.75), (49, 0.5)]),
        ("G2 K100 rho_c 3.182e-3 (maximum mass)", Tov::solve(100.0, 2.0, 3.182e-3), vec![(41, 0.4)]),
        ("G2 K100 rho_c 7.993e-3 (unstable)", Tov::solve(100.0, 2.0, 7.993e-3), vec![(33, 0.35), (49, 0.25)]),
        ("APR4 rho_c 1.45e-3", Tov::solve_cold(&apr, 1.45e-3), vec![(41, 0.4)]),
        ("APR4 rho_c 2.2e-3", Tov::solve_cold(&apr, 2.2e-3), vec![(41, 0.35)]),
        ("APR4 rho_c 3.0e-3", Tov::solve_cold(&apr, 3.0e-3), vec![(41, 0.35)]),
        ("APR4 rho_c 4.0e-3", Tov::solve_cold(&apr, 4.0e-3), vec![(41, 0.35)]),
    ];
    for (name, tov, grids) in &cases {
        println!(" {name}: M = {:.5}, R = {:.4}, M/R = {:.4}, isotropic R = {:.3}", tov.mass, tov.radius, tov.mass / tov.radius, tov.radius_isotropic);
        for &(n, h) in grids {
            let t = cpu(); let mt = TovMatter(tov); let pr = XctsProblem { matter: Some(&mt), ..Default::default() };
            match xsolve(&pr, &XctsGrid::new(n, h, [0.0; 3]), &XctsOptions::default()) {
                Err(e) => println!("   n = {n}, h = {h}: ERROR {e} ({:.0} s CPU)", cpu() - t),
                Ok(s) => { let ((g, _, a, _), _) = tov.at([0.0; 3]); let p = s.at([0.0; 3]).unwrap(); let ro = (n as f64 - 9.0) / 2.0 * h; let u = s.regular_at([ro, 0.0, 0.0]).unwrap()[0];
                    println!("   n = {n}, h = {h}: psi(0) = {:.6} (TOV {:.6}), lapse(0) = {:.6} (TOV {a:.6}), mass from psi at r = {ro:.1}: {:.5} (TOV {:.5}); Newton {}, linear {}, residual {:.1e}, {:.0} s CPU", p.psi, g[0].powf(0.25), p.lapse, 2.0 * ro * u, tov.mass, s.newton_iterations, s.linear_iterations, s.residual, cpu() - t) }
            }
        }
    }
    println!("== XCTS that does not converge");
    let tov = Tov::solve(100.0, 2.0, 1.28e-3); let mt = TovMatter(&tov);
    for (name, o) in [("max_newton = 2", XctsOptions { max_newton: 2, ..Default::default() }), ("max_linear = 1", XctsOptions { max_linear: 1, ..Default::default() }), ("max_linear = 1, tolerance 1e-4", XctsOptions { max_linear: 1, tolerance: 1e-4, ..Default::default() }), ("tolerance 1e-4", XctsOptions { tolerance: 1e-4, ..Default::default() })] {
        let pr = XctsProblem { matter: Some(&mt), ..Default::default() };
        match xsolve(&pr, &XctsGrid::new(33, 0.75, [0.0; 3]), &o) { Err(e) => println!("   star, {name}: ERROR {e}"), Ok(s) => println!("   star, {name}: accepted, psi(0) = {:.8}, Newton {}, residual {:.1e}", s.at([0.0; 3]).unwrap().psi, s.newton_iterations, s.residual) }
    }
    for s in [1.0, 5.0, 20.0, 100.0] {
        let bh = BowenYork { mass: 1.0, position: [0.125; 3], momentum: [0.0; 3], spin: [0.0, 0.0, s] };
        let sp = TwoPunctures::solve(&[BowenYork { position: [0.0; 3], spin: [s, 0.0, 0.0], ..bh }], SpectralResolution { n_a: 32, n_b: 32, n_phi: 4 }).map(|t| t.adm_mass());
        match xsolve(&XctsProblem { black_holes: vec![bh], ..Default::default() }, &XctsGrid::new(41, 0.25, [0.0; 3]), &XctsOptions::default()) { Err(e) => println!("   hole with S = {s} m^2: ERROR {e}"), Ok(x) => { let u = x.regular_at([4.0, 0.1, 0.1]).unwrap()[0]; println!("   hole with S = {s} m^2: accepted, mass from u at r = 4: {:.4} (spectral {:?}), Newton {}, residual {:.1e}", 1.0 + 2.0 * dist([4.0, 0.1, 0.1], [0.125; 3]) * u, sp, x.newton_iterations, x.residual) } }
    }
}

// ---------------------------------------------------------------- the two puncture solvers
fn r1() -> Vec<BowenYork> { vec![BowenYork { mass: 0.483, position: [3.257, 0.0, 0.0], momentum: [0.0, 0.133, 0.0], spin: [0.0; 3] }, BowenYork { mass: 0.483, position: [-3.257, 0.0, 0.0], momentum: [0.0, -0.133, 0.0], spin: [0.0; 3] }] }
fn face_mass(u: &[f64], n: usize, h: f64) -> f64 { let c = (n - 1) / 2; let r = c as f64 * h; let at = |i: usize, j: usize, k: usize| u[(i * n + j) * n + k]; [at(0, c, c), at(n - 1, c, c), at(c, 0, c), at(c, n - 1, c), at(c, c, 0), at(c, c, n - 1)].iter().sum::<f64>() / 6.0 * 2.0 * r }
fn fd_probe() {
    println!("== level 1 alone of the finite-difference solver, outer boundary at 80 (R1 binary; exact M_ADM 0.99570331, u carries 0.02970331)");
    for (n, h) in [(81usize, 2.0), (97, 5.0 / 3.0), (121, 4.0 / 3.0), (161, 1.0)] {
        let t = cpu(); match BowenYorkData::solve(r1(), n, h, 1e-10) { Err(e) => println!("   h = {h:.4}: ERROR {e}"), Ok(d) => println!("   h = {h:.4} ({n}^3): mass {:.6}, u carries {:.5} ({:+.1} %), {} iterations, {:.0} s CPU", 0.966 + face_mass(&d.u, n, h), face_mass(&d.u, n, h), 100.0 * (face_mass(&d.u, n, h) / 0.02970331 - 1.0), d.iterations, cpu() - t) }
    }
    println!("== the same grid through kind = \"xcts\" (n = 49, h = 2)");
    let d = BowenYorkData::solve(r1(), 49, 2.0, 1e-10).unwrap(); println!("   punctures: {:.6}", 0.966 + face_mass(&d.u, 49, 2.0));
    let t = cpu(); let x = xsolve(&XctsProblem { black_holes: r1(), ..Default::default() }, &XctsGrid::new(49, 2.0, [0.0; 3]), &XctsOptions::default()).unwrap(); println!("   xcts: {:.6} ({:.0} s CPU)", 0.966 + face_mass(&x.fields[..49 * 49 * 49], 49, 2.0), cpu() - t);
}
fn time_probe() {
    println!("== cost of the spectral solver (one thread)");
    let t = cpu(); let tp = TwoPunctures::solve(&r1(), SpectralResolution::default()).unwrap(); println!("   solve 40x40x16: {:.1} s CPU", cpu() - t);
    let tq = { let t = cpu(); let q = TwoPunctures::solve(&r1(), SpectralResolution { n_a: 32, n_b: 32, n_phi: 8 }).unwrap(); println!("   solve 32x32x8: {:.1} s CPU", cpu() - t); q };
    for (nm, q) in [("40x40x16", &tp), ("32x32x8", &tq)] { let n = 40000; let t = cpu(); let mut s = 0.0; for i in 0..n { let f = i as f64; s += q.u([10.0 * (1.1 * f).sin(), 10.0 * (0.7 * f).cos(), 10.0 * (0.3 * f).sin()]); } let dt = (cpu() - t) / n as f64; println!("   evaluation {nm}: {:.2} us per point ({s:.3}); the 2,672,514 points of binary_r1: {:.0} s CPU", dt * 1e6, dt * 2672514.0); }
    let worst = (0..400).map(|i| { let f = i as f64; let x = [10.0 * (1.1 * f).sin(), 10.0 * (0.7 * f).cos(), 10.0 * (0.3 * f).sin()]; (tp.u(x) - tq.u(x)).abs() }).fold(0.0, f64::max); println!("   largest difference of the two: {worst:.1e}");
}
fn restrict(parent: &mut Z4cGrid, child: &Z4cGrid, offset: V) { // copy of mesh/refinement.rs:137
    let (nc, np) = (child.n(), parent.n()); let st = child.raw().len() / (nc * nc * nc);
    let off: [usize; 3] = std::array::from_fn(|a| ((np - 1) / 2) as i64 + (offset[a] / parent.h()).round() as i64 - ((nc - 1) / 4) as i64).map(|v| v as usize);
    let lo = MARGIN + MARGIN % 2;
    for cx in (lo..nc - lo).step_by(2) { for cy in (lo..nc - lo).step_by(2) { for cz in (lo..nc - lo).step_by(2) {
        let (bc, bp) = (child.index(cx, cy, cz), parent.index(off[0] + cx / 2, off[1] + cy / 2, off[2] + cz / 2)); let v = child.raw()[bc..bc + st].to_vec(); parent.raw_mut()[bp..bp + st].copy_from_slice(&v);
    } } }
}
fn kink_probe(path: &str) {
    let rf = parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    println!("== roemer check says about the data:"); for l in runner::describe(&rf).lines().filter(|l| l.to_lowercase().contains("punct") || l.to_lowercase().contains("initial") || l.to_lowercase().contains("bowen")) { println!("   | {l}"); } for l in runner::notes_before(&rf) { println!("   note | {l}"); }
    let ps: Vec<BowenYork> = match &rf.initial_data { InitialDataSpec::Punctures(ps, _) => ps.iter().map(|p| BowenYork { mass: p.mass, position: p.position, momentum: p.momentum, spin: p.spin }).collect(), _ => panic!() };
    let t = cpu(); let mut fd = runner::build(&rf).unwrap(); println!("   runner::build, finite differences: {:.0} s CPU", cpu() - t);
    let t = cpu(); let tp = TwoPunctures::solve(&ps, SpectralResolution { n_a: 32, n_b: 32, n_phi: 8 }).unwrap(); let adm = tp.adm(InitialLapse::PreCollapsed);
    let mut sp: Vec<Z4cGrid> = (0..4).map(|l| { let nd = &fd.levels[l][0]; let mut g = Z4cGrid::new(nd.grid.n(), nd.grid.h(), Z4cBoundary::Sommerfeld); let o = nd.origin; g.fill_from_adm(|y| adm([y[0] + o[0], y[1] + o[1], y[2] + o[2]])); g }).collect();
    println!("   spectral data on levels 1 to 4: {:.0} s CPU", cpu() - t);
    println!("== constraint around the edge of each finer box after restriction (as in the first step): max |H|, sum |H| h^3, mass (1/16 pi) sum H psi^5 h^3");
    for l in (0..3).rev() {
        let (oc, op) = (fd.levels[l + 1][0].origin, fd.levels[l][0].origin); let off = [oc[0] - op[0], oc[1] - op[1], oc[2] - op[2]];
        { let (a, b) = fd.levels.split_at_mut(l + 1); restrict(&mut a[l][0].grid, &b[0][0].grid, off); }
        { let (a, b) = sp.split_at_mut(l + 1); restrict(&mut a[l], &b[0], off); }
        let (hc, nc) = (sp[l + 1].h(), sp[l + 1].n()); let edge = (nc - 1) as f64 / 2.0 * hc - (MARGIN + MARGIN % 2) as f64 * hc;
        for (nm, g) in [("finite differences", &fd.levels[l][0].grid), ("spectral", &sp[l])] {
            let (n, h) = (g.n(), g.h()); let (ham, _) = g.constraint_fields(None); let (mut mx, mut sa, mut ms, mut all) = (0.0f64, 0.0, 0.0, 0.0);
            for i in 4..n - 4 { for j in 4..n - 4 { for k in 4..n - 4 { let p = g.point(i, j, k); let q = (0..3).map(|a| (p[a] - off[a]).abs()).fold(0.0, f64::max); let hh = ham[(i * n + j) * n + k]; let psi5 = g.get(i, j, k, 0).powf(-1.25); if q > edge + 3.5 * h { all += hh * psi5 * h * h * h / (16.0 * PI); } if (q - edge).abs() <= 3.5 * h { mx = mx.max(hh.abs()); sa += hh.abs() * h * h * h; ms += hh * psi5 * h * h * h / (16.0 * PI); } } } }
            println!("   level {} (h = {h}) at the edge of level {} (|x| = {edge:.2}), {nm:<18}: max |H| {mx:.2e}, sum {sa:.2e}, mass {ms:+.2e}; farther out {all:+.1e}", l + 1, l + 2);
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a[1].as_str() {
        "read" => read_probe(&PathBuf::from(&a[2])), "tov" => tov_probe(), "stars" => stars_probe(), "xcts" => xcts_probe(), "fd" => fd_probe(), "time" => time_probe(), "kink" => kink_probe(&a[2]),
        "tovbad" => { let s = Tov::solve(a[2].parse().unwrap(), a[3].parse().unwrap(), a[4].parse().unwrap()); println!("M {} R {}", s.mass, s.radius); } _ => panic!(),
    }
}
