//! The golden states of the fluid's option combinations (recorded before cleanup B7, which replaced the constructor
//! ladders `new`/`with_scheme`/`with_atmosphere` with one `FluidOptions`): a TOV star on one level (the point fluid)
//! and on two levels (the cell fluid of a refined tree), set up with each equation of state, atmosphere treatment and
//! scheme, then stepped a few times, Cowling and coupled; the magnetic field and the neutrino leakage switched on
//! after the construction. Per case the SHA-256 of every conserved and primitive value (and Y_e, T, the magnetic
//! variables where present) after the construction and after the steps, in `golden/fluid_options.txt`.
//!
//! Record with `ROEMER_GOLDEN_RECORD=1`; an interface change must leave the record as it is.

use numerical_relativity::run::checkpoint::sha256::{hex, sha256};
use numerical_relativity::hydro::eos::{Eos, Hybrid, PiecewisePolytrope, Tabulated};
use numerical_relativity::hydro::fluid3d::{Atmosphere, FailedRecovery, Fluid3d, Prim5, Tov};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::path::{Path, PathBuf};

fn record_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/fluid_options.txt")
}

/// Bytes of a list of floats (their bits).
fn bits<'a>(out: &mut Vec<u8>, xs: impl IntoIterator<Item = &'a f64>) {
    for x in xs {
        out.extend_from_slice(&x.to_bits().to_le_bytes());
    }
}

fn digest_point(f: &Fluid3d) -> String {
    let mut b = Vec::new();
    bits(&mut b, f.u.iter().flatten());
    bits(&mut b, f.q.iter().flatten());
    hex(&sha256(&b))
}

fn digest_tree(t: &FluidTree) -> String {
    let mut b = Vec::new();
    for f in t.fluids.iter().flatten() {
        bits(&mut b, f.u.iter().flatten());
        bits(&mut b, f.q.iter().flatten());
        bits(&mut b, &f.dye);
        bits(&mut b, &f.ye);
        bits(&mut b, &f.temp);
        bits(&mut b, &f.mag);
        bits(&mut b, f.tau.iter().flatten());
    }
    for nd in t.tree.levels.iter().flatten() {
        bits(&mut b, nd.grid.raw());
    }
    hex(&sha256(&b))
}

/// The equations of state of the record: the Γ-law, a piecewise polytrope with a thermal part, a synthetic table.
fn eoses() -> Vec<(&'static str, Eos)> {
    let table: &'static numerical_relativity::hydro::eos::tabulated::Table = Box::leak(Box::new(numerical_relativity::hydro::eos::tabulated::ideal_gas(2.0, 1e-2, [61, 41, 13])));
    vec![
        ("gamma2", Eos::from(numerical_relativity::hydro::eos::GammaLaw { gamma: 2.0 })),
        ("hybrid", Eos::from(Hybrid { cold: PiecewisePolytrope::new(100.0, &[2.0], &[]).unwrap(), gamma_th: 1.75 })),
        ("table", Eos::from(Tabulated::new(table, 1e-3, -1.0))),
    ]
}

fn atmospheres() -> Vec<(&'static str, Atmosphere)> {
    vec![
        ("default", Atmosphere::default()),
        ("keep", Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() }),
        ("custom", Atmosphere { threshold: 10.0, reset_below: Some(1e-7), cold_below: Some(1e-5), profile: Some((6.0, 2.0)), pressure_floor: Some(1e-20), failed_recovery: FailedRecovery::KeepDensity, rho_floor: None, temperature_power: None, cold_k: None }),
    ]
}

fn schemes() -> Vec<(&'static str, FluidScheme)> {
    vec![
        ("mc", FluidScheme::default()),
        ("wenoz-hllc", FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: false, ..FluidScheme::default() }),
        ("ppm-pos", FluidScheme { reconstruction: Reconstruction::Ppm, riemann: Riemann::Hlle, positivity: true, ..FluidScheme::default() }),
        ("mp5-hllc-pos", FluidScheme { reconstruction: Reconstruction::Mp5, riemann: Riemann::Hllc, positivity: true, ..FluidScheme::default() }),
    ]
}

/// The star (K = 100, Γ = 2, ρ_c = 1.28e-3) with a small inward velocity, so that the fluxes are not zero.
fn star() -> (std::sync::Arc<Tov>, impl Fn([f64; 3]) -> Prim5 + Sync + Clone) {
    let tov = std::sync::Arc::new(Tov::solve(100.0, 2.0, 1.28e-3));
    let t = tov.clone();
    (tov, move |x: [f64; 3]| {
        let mut q = t.at(x).1;
        if q[0] > 1e-8 {
            for a in 0..3 {
                q[1 + a] = -0.01 * x[a] / 8.0;
            }
        }
        q
    })
}

/// The point fluid of `o` (the interface under test; recorded through `Fluid3d::with_atmosphere` and the `scheme`
/// field).
fn point_fluid(g: &Z4cGrid, o: FluidOptions, prim: impl Fn([f64; 3]) -> Prim5) -> Fluid3d {
    Fluid3d::new(g, o, prim)
}

/// The refined fluid of `o` (the interface under test; recorded through `FluidTree::with_atmosphere`).
fn tree_fluid(t: RefinedTree, o: FluidOptions, prim: impl Fn([f64; 3]) -> Prim5 + Sync, cowling: bool) -> FluidTree {
    FluidTree::new(t, o, prim, Z4cParams::default(), 0.1, cowling).unwrap()
}

fn point_cases() -> Vec<(String, String)> {
    let (tov, prim) = star();
    let mut out = Vec::new();
    let mut g = Z4cGrid::new(25, 0.8, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| tov.at(x).0);
    for (en, eos) in eoses().into_iter().filter(|(n, _)| *n != "table") {
        for (an, atm) in atmospheres() {
            for (sn, scheme) in schemes() {
                let mut f = point_fluid(&g, FluidOptions::new(eos, 1e-10).with_atmosphere(atm).with_scheme(scheme), &prim);
                let d0 = digest_point(&f);
                for _ in 0..3 {
                    f.step(0.2).unwrap();
                }
                out.push((format!("point:{en}/{an}/{sn}"), format!("{d0} {}", digest_point(&f))));
            }
        }
    }
    out
}

fn tree(tov: &Tov) -> RefinedTree {
    let boxes = [vec![(25usize, 1.0f64, [0.0f64; 3])], vec![(25, 0.5, [0.0; 3])]];
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(|x| tov.at(x).0);
    t
}

fn tree_cases() -> Vec<(String, String)> {
    let (tov, prim) = star();
    let mut out = Vec::new();
    let run = |name: String, opts: FluidOptions, cowling: bool, out: &mut Vec<(String, String)>, setup: &dyn Fn(&mut FluidTree)| {
        let mut f = tree_fluid(tree(&tov), opts, &prim, cowling);
        setup(&mut f);
        let d0 = digest_tree(&f);
        for _ in 0..2 {
            f.step(0.25).unwrap();
        }
        out.push((name, format!("{d0} {}", digest_tree(&f))));
    };
    for (en, eos) in eoses() {
        for (an, atm) in atmospheres() {
            for (sn, scheme) in schemes() {
                let opts = FluidOptions::new(eos, 1e-10).with_atmosphere(atm).with_scheme(scheme);
                run(format!("tree:{en}/{an}/{sn}/cowling"), opts, true, &mut out, &|_| {});
            }
        }
        let opts = FluidOptions::new(eos, 1e-10).with_reconstruction(Reconstruction::WenoZ).with_failed_recovery(FailedRecovery::KeepDensity);
        run(format!("tree:{en}/coupled"), opts, false, &mut out, &|_| {});
    }
    let gamma = FluidOptions::new(numerical_relativity::hydro::eos::GammaLaw::new(2.0), 1e-10);
    run("tree:gamma2/mhd".into(), gamma, true, &mut out, &|f| f.enable_mhd(numerical_relativity::hydro::mhd::MhdParams::new(0.5), |x, p| [-x[1] * 1e-3 * p, x[0] * 1e-3 * p, 0.0]).unwrap());
    run("tree:gamma2/mhd/coupled".into(), gamma.with_scheme(schemes()[1].1), false, &mut out, &|f| f.enable_mhd(numerical_relativity::hydro::mhd::MhdParams::plain(0.5), |x, p| [-x[1] * 1e-3 * p, x[0] * 1e-3 * p, 0.0]).unwrap());
    let table = eoses()[2].1;
    run("tree:table/leakage".into(), FluidOptions::new(table, 1e-10), true, &mut out, &|f| {
        f.enable_leakage(numerical_relativity::hydro::neutrinos::Leakage { initial_sweeps: 16, ..Default::default() }).unwrap();
    });
    out
}

#[test]
fn fluid_states_are_unchanged_for_every_option_combination() {
    let mut now = point_cases();
    now.extend(tree_cases());
    if std::env::var("ROEMER_GOLDEN_RECORD").is_ok_and(|v| v == "1") {
        let mut out = String::from("# fluid option combinations: SHA-256 of the state after the construction and after the steps; solver/tests/fluid_options_golden.rs\n");
        for (n, l) in &now {
            out += &format!("{n} {l}\n");
        }
        std::fs::write(record_path(), out).unwrap();
    }
    let recorded = std::fs::read_to_string(record_path()).unwrap();
    let table: Vec<(&str, &str)> = recorded.lines().filter(|l| !l.starts_with('#')).map(|l| l.split_once(' ').unwrap()).collect();
    let (mut missing, mut changed) = (Vec::new(), Vec::new());
    for (n, l) in &now {
        match table.iter().find(|(m, _)| m == n) {
            None => missing.push(n.clone()),
            Some((_, r)) if r != l => changed.push(n.clone()),
            Some(_) => {}
        }
    }
    println!("fluid options: {} cases checked", now.len());
    assert!(changed.is_empty(), "the state changed for:\n{}", changed.join("\n"));
    assert!(missing.is_empty(), "cases without a record (record with ROEMER_GOLDEN_RECORD=1):\n{}", missing.join("\n"));
    assert_eq!(table.len(), now.len(), "recorded cases that no longer exist: record again");
}
