//! The start that satisfies the gauge constraint (`[gauge] fit_start`): criteria 1 to 6 of verification/harmonic-start-0.19/PLAN.md.

use super::data::{self, KerrSchild};
use super::equations::{self, GhDerivs, GhParams, G, H, NF, Q, SYM4};
use super::run::build;
use super::runfile::parse;
use super::tree::GhTree;
use super::GhGrid;

const HARMONIC: &str = "source = \"harmonic\"";
const DAMPED: &str = "source = \"harmonic\"\nmu_l = 0.3\nmu_s = 0.3";
const SPEEDS: [f64; 2] = [0.0, 0.1];

/// A hole of mass 1 at the origin, excised inside r = 1.5M.
fn hole(spacing: f64, points: usize, levels: usize, spin: f64, speed: f64, gauge: &str) -> String {
    format!(
        "format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing}\npoints = {points}\nlevels = {levels}\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nkerr_a = {spin}\n\
         position = [0.0, 0.0, 0.0]\nvelocity = [{speed}, 0.0, 0.0]\n[gauge]\n{gauge}\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n[[excision]]\nbody = 1\nradius = 1.5\n"
    )
}

fn start(text: &str) -> (GhTree, GhParams) {
    let rf = parse(text).unwrap();
    (build(&rf).unwrap(), rf.params)
}

fn fitted(gauge: &str) -> String {
    format!("{gauge}\nfit_start = true")
}

fn evolved(g: &GhGrid) -> impl Iterator<Item = (usize, [f64; 3])> + '_ {
    let [_, ny, nz] = g.dims();
    (0..g.npts()).filter(|&p| g.active(p)).map(move |p| (p, g.point(p / (ny * nz), (p / nz) % ny, p % nz)))
}

fn largest(v: impl IntoIterator<Item = f64>) -> f64 {
    v.into_iter().fold(0.0, |a: f64, b| if b.is_nan() { f64::INFINITY } else { a.max(b.abs()) })
}

/// Criterion 1: with the derivatives of the metric's formula, C_a is zero to rounding at every evolved point.
#[test]
fn a_fitted_start_satisfies_the_constraint_to_rounding() {
    for speed in SPEEDS {
        for spin in [0.0, 0.5] {
            for gauge in [HARMONIC, DAMPED] {
                let ks = KerrSchild { spin, velocity: [speed, 0.0, 0.0], ..KerrSchild::schwarzschild(1.0) };
                let of = |gauge: &str| {
                    let (t, p) = start(&hole(0.4, 25, 1, spin, speed, gauge));
                    let g = &t.levels[0][0].grid;
                    largest(evolved(g).flat_map(|(i, x)| {
                        let d = data::metric_derivatives(&ks, 0.0, x);
                        equations::constraint(&g.raw()[i * NF..][..NF], &GhDerivs { dg: [d[1], d[2], d[3]], ..GhDerivs::default() }, &p)
                    }))
                };
                let (with, without) = (of(&fitted(gauge)), of(gauge));
                println!("speed {speed}, spin {spin}, {gauge:?}: |C_a| at most {with:.1e}; without the option {without:.1e}");
                assert!(with <= 1e-12, "{with:e}");
                assert!(without > 0.1, "nothing to do: {without:e}");
            }
        }
    }
}

/// Criteria 2 and 3: with the grid's differences C_a falls at fourth order, and is at every point that of the same hole with the source of
/// its own coordinates: the error of the differences of the metric alone.
#[test]
fn the_grids_constraint_of_a_fitted_start_converges() {
    for speed in SPEEDS {
        let mut rms = Vec::new();
        for (spacing, points) in [(0.4, 25), (0.2, 49), (0.1, 97)] {
            let of = |gauge: &str| {
                let (t, p) = start(&hole(spacing, points, 1, 0.0, speed, gauge));
                let g = &t.levels[0][0].grid;
                let keep = |x: [f64; 3]| x.iter().map(|x| x * x).sum::<f64>() > 4.0 && x.iter().all(|x| x.abs() < 3.6 + 1e-9);
                (g.constraint_rms(&p, keep), g.constraint_field(&p))
            };
            let ((with, a), (without, _), (own, b)) = (of(&fitted(HARMONIC)), of(HARMONIC), of("source = \"initial\""));
            assert!(a.iter().zip(&b).all(|(a, b)| a.is_nan() == b.is_nan()));
            let apart = largest(a.iter().zip(&b).filter(|(a, _)| !a.is_nan()).map(|(a, b)| a - b));
            println!("speed {speed}, h = {spacing}: RMS |C| {with:.3e}, without the option {without:.3e}, source \"initial\" {own:.3e}; at most {apart:.1e} apart");
            assert!(apart <= 1e-11, "{apart:e}");
            rms.push(with);
        }
        let order = |k: usize| (rms[k] / rms[k + 1]).log2();
        println!("speed {speed}: orders {:.2} and {:.2}", order(0), order(1));
        assert!(order(1) >= 3.5, "{rms:?}");
    }
}

/// Criteria 4 and 5: the option changes Q_ta and no bit of g_ab, Q_ij, H_a, K_ij, or the Hamiltonian and momentum constraints, on any level.
#[test]
fn a_fitted_start_leaves_the_rest_as_it_is() {
    for speed in SPEEDS {
        for gauge in [HARMONIC, DAMPED] {
            let [with, without] = [fitted(gauge), gauge.into()].map(|g| start(&hole(0.4, 33, 2, 0.5, speed, &g)).0);
            for (a, b) in with.levels.iter().flatten().zip(without.levels.iter().flatten()) {
                let (a, b) = (&a.grid, &b.grid);
                let mut changed = 0;
                for (i, (u, v)) in a.raw().iter().zip(b.raw()).enumerate() {
                    let time = (Q..Q + 4).contains(&(i % NF));
                    changed += (time && u.to_bits() != v.to_bits()) as usize;
                    assert!(time || u.to_bits() == v.to_bits(), "field {} at point {}: {u:e} and {v:e}", i % NF, i / NF);
                }
                assert!(changed > a.npts(), "only {changed} values changed");
                let same = |x: &[f64], y: &[f64]| x.iter().zip(y).all(|(x, y)| x.to_bits() == y.to_bits());
                assert!(a.adm_all().iter().zip(&b.adm_all()).all(|(x, y)| same(&x.0, &y.0) && same(&x.1, &y.1) && x.2.to_bits() == y.2.to_bits() && same(&x.3, &y.3)));
                let [x, y] = [a, b].map(|g| g.to_z4c().constraints_in_shell([0.0; 3], 3.2, 4.8));
                println!("speed {speed}, h = {}: Hamiltonian {:.6e}, momentum {:.6e}, {} points", a.h(), x.hamiltonian_rms, x.momentum_rms, x.points);
                assert!(x.points > 0 && x.hamiltonian_rms > 0.0);
                assert!(same(&[x.hamiltonian_rms, x.momentum_rms], &[y.hamiltonian_rms, y.momentum_rms]));
            }
        }
    }
}

/// Criterion 6: where the source is that of the data's own coordinates, the fit finds the data's own Q_ta again.
#[test]
fn fitting_a_start_that_fits_changes_nothing() {
    for speed in SPEEDS {
        let ks = KerrSchild { spin: 0.5, velocity: [speed, 0.0, 0.0], ..KerrSchild::schwarzschild(1.0) };
        let (t, p) = start(&hole(0.4, 25, 1, 0.5, speed, "source = \"initial\""));
        let g = &t.levels[0][0].grid;
        let most = largest(evolved(g).flat_map(|(_, x)| {
            let before = data::fields(&ks, 0.0, x);
            let mut u = before;
            let d = data::metric_derivatives(&ks, 0.0, x);
            equations::fit_start(&mut u, &[d[1], d[2], d[3]], &p);
            assert!((0..NF).all(|f| (Q..Q + 4).contains(&f) || u[f].to_bits() == before[f].to_bits()));
            (0..4).map(move |a| u[Q + SYM4[0][a]] - before[Q + SYM4[0][a]]).collect::<Vec<_>>()
        }));
        println!("speed {speed}: Q_ta changes by at most {most:.1e}");
        assert!(most <= 1e-11, "{most:e}");
        assert_eq!((G, H), (0, 20));
    }
}

/// The key is off by default, and refused by name where it would change nothing.
#[test]
fn the_key_of_the_fitted_start() {
    let of = |gauge: &str| parse(&hole(0.4, 25, 1, 0.0, 0.1, gauge));
    assert!(!of(HARMONIC).unwrap().fit_start);
    for gauge in [HARMONIC, DAMPED, "mu_l = 0.3", "mu_s = 0.3"] {
        assert!(of(&fitted(gauge)).unwrap().fit_start, "{gauge}");
    }
    let e = of(&fitted("source = \"initial\"")).unwrap_err();
    assert!(e.contains("[gauge] fit_start") && e.contains("no effect"), "{e}");
}

/// A checkpoint from before the key goes on without it and not with it, and no branch may change it: it belongs to the start.
#[test]
fn a_checkpoint_without_the_key_counts_as_off() {
    let of = |gauge: &str| parse(&hole(0.4, 25, 1, 0.0, 0.1, gauge)).unwrap().identity;
    let (off, on) = (of(HARMONIC), of(&fitted(HARMONIC)));
    let mut old = off.clone();
    old.settings.retain(|(k, _)| k != "[gauge] fit_start");
    assert_eq!(old.settings.len() + 1, off.settings.len());
    off.may_resume(&old, "a.ckpt").unwrap();
    assert!(on.may_resume(&old, "a.ckpt").unwrap_err().contains("[gauge] fit_start"));
    assert!(on.may_branch(&old).is_err());
}
