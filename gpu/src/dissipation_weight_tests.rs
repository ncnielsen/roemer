//! The dissipation times √χ (`Z4cParams::dissipation_weight`) on the card against the processor, bit for bit: right-hand sides, the integrators,
//! a periodic grid and fixed refinement. Run files: `tests/dissipation_weight_on_the_card.rs`; blocks on several cards:
//! `multi/tests/dissipation_weight.rs`; two computers: `tests/golden_computers.rs`.
use crate::cosmology::GpuPeriodic;
use crate::z4c_tests::{an_option_matches_cpu, em_grid, test_grid};
use crate::{gpu_available, GpuRefined, GpuZ4c, Storage};
use numerical_relativity::mesh::refinement::{nested_cubes, Refined};
use numerical_relativity::spacetime::z4c::{DissipationWeight, Formulation, Gauge, Z4cParams, Z4C_FIELDS, Z_CHI};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn on(p: Z4cParams) -> Z4cParams {
    p.with_dissipation_weight(DissipationWeight::SqrtChi)
}

fn off(p: Z4cParams) -> Z4cParams {
    p.with_dissipation_weight(DissipationWeight::One)
}

/// Assert the same bits (every NaN is the same).
fn same(label: &str, cpu: &[f64], gpu: &[f64]) {
    let bits = |v: f64| if v.is_nan() { f64::NAN.to_bits() } else { v.to_bits() };
    let bad = cpu.iter().zip(gpu).filter(|(a, b)| bits(**a) != bits(**b)).count();
    println!("{label}: {bad} of {} values differ", cpu.len());
    assert!(cpu.len() == gpu.len() && bad == 0, "{label}: {bad} of {} values differ", cpu.len());
}

fn skip(test: &str) -> bool {
    let none = !gpu_available();
    if none {
        println!("{test} skipped: no GPU device");
    }
    none
}

/// GP22, with the parts of GP20: the right-hand side (band included, with NewRad too), fused RK4, low storage without and with RAM
/// expansion; every formulation, with the shift weight, with κ₁/α (the neighbouring bit of the kernels' flag word) and with matter.
#[test]
fn gpu_dissipation_weight_matches_cpu() {
    if skip("GP22") {
        return;
    }
    let (n, h, z4c) = (25, 0.3, on(Z4cParams::default()));
    let (divided, shifted) = (z4c.with_damping(0.5, 0.2).with_damping_divided_by_lapse(true), z4c.with_ko_shift_weight(8.0 / 3.0));
    let cases = [
        ("Z4c, Sommerfeld", test_grid(n, h), z4c, 0.1, None),
        ("Z4c, NewRad", test_grid(n, h), z4c, 0.1, Some(4.0)),
        ("Z4c, shift weight", test_grid(n, h), shifted, 0.1, Some(4.0)),
        ("Z4c, shift weight, σ₀ = 0", test_grid(n, h), shifted, 0.0, None),
        ("Z4c, damping divided by the lapse", test_grid(n, h), divided, 0.1, None),
        ("CCZ4, damping divided by the lapse, NewRad", test_grid(n, h), divided.with_formulation(Formulation::Ccz4), 0.05, Some(2.0)),
        ("Z4cc, harmonic", test_grid(n, h), z4c.with_formulation(Formulation::Z4cc).with_gauge(Gauge::harmonic()), 0.05, None),
        ("BSSN", test_grid(n, h), z4c.with_formulation(Formulation::Bssn), 0.1, None),
        ("Einstein–Maxwell, NewRad", em_grid(n, h), z4c, 0.05, Some(1.0)),
    ];
    an_option_matches_cpu("GP22", n, h, cases, off, 4);
}

/// Points with χ = 0, −0, below 0, tiny and NaN: the right-hand sides agree there too, and no value is lost that the plain dissipation has.
#[test]
fn points_whose_chi_is_not_positive() {
    if skip("chi not positive") {
        return;
    }
    let (n, h) = (25, 0.3);
    let mut g = test_grid(n, h);
    for (k, p) in (0..n * n * n).step_by(97).enumerate() {
        g.raw_mut()[p * Z4C_FIELDS + Z_CHI] = [0.0, -0.0, -1e-9, 1e-12, -0.5, f64::NAN][k % 6];
    }
    for (name, p) in [("plain", Z4cParams::default()), ("shift weight", Z4cParams::default().with_ko_shift_weight(1.5))] {
        let mut z = GpuZ4c::for_grid(&g, Storage::Rk4).unwrap();
        z.rhs(&on(p), 0.2).unwrap();
        let card = z.download_rhs().unwrap();
        same(name, &g.rhs(&on(p), 0.2), &card);
        assert!(!g.rhs(&p, 0.2).iter().zip(&card).any(|(a, b)| a.is_finite() && !b.is_finite()), "{name}: a new NaN");
    }
}

/// Data that vary in every direction and are periodic with length `l`; χ away from 1.
fn data(l: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
    move |x| {
        let s: [f64; 3] = std::array::from_fn(|a| (2.0 * std::f64::consts::PI * x[a] / l).sin());
        let (e, m) = (0.03, 1.5 + 0.4 * s[0]);
        ([m + e * s[1], e * s[2], 0.5 * e * s[0], m - e * s[0], e * s[1], m + e * s[2]], [e * s[0], 0.2 * e, e * s[1], 0.0, -e * s[2], 0.4 * e * s[0]], 1.0 - e * s[0], [e * s[1], -e * s[2], e * s[0]])
    }
}

#[test]
fn a_periodic_grid_steps_as_on_the_processor() {
    if skip("a periodic grid with the dissipation weighted") {
        return;
    }
    let p = on(Z4cParams::default().with_formulation(Formulation::Ccz4));
    let mut g = Z4cGrid::new(14, 0.3, Z4cBoundary::Periodic);
    g.fill_from_adm(data(14.0 * 0.3));
    let (mut z, mut plain) = (GpuPeriodic::of_grid(&g, p, 0.1).unwrap(), g.clone());
    for _ in 0..3 {
        g.step_rk4(0.07, &p, 0.1);
        plain.step_rk4(0.07, &off(p), 0.1);
        z.step(0.07, 0.0).unwrap();
    }
    let mut out = vec![0.0; g.raw().len()];
    z.download(&mut out).unwrap();
    same("periodic", g.raw(), &out);
    assert_ne!(g.raw(), plain.raw());
}

/// Fixed refinement (`GpuRefined`; trees are compared through run files).
#[test]
fn fixed_refinement_steps_as_on_the_processor() {
    if skip("fixed refinement with the dissipation weighted") {
        return;
    }
    let p = on(Z4cParams::default());
    let start = || {
        let mut r = Refined::new(nested_cubes(21, 0.4, 3));
        r.fill_from_adm(data(8.0));
        r
    };
    let (mut r, mut plain, mut card) = (start(), start(), start());
    let mut z = GpuRefined::new(&r).unwrap();
    for _ in 0..2 {
        r.step(0.1, &p, 0.1);
        plain.step(0.1, &off(p), 0.1);
        z.step(0.1, &p, 0.1).unwrap();
    }
    z.download_into(&mut card).unwrap();
    for (l, ((a, b), c)) in r.levels.iter().zip(&card.levels).zip(&plain.levels).enumerate() {
        same(&format!("level {l}"), a.raw(), b.raw());
        assert_ne!(a.raw(), c.raw(), "level {l}");
    }
}
