//! The equations at random points off the constraint surface, against answers computed with 50 digits by programs that share nothing with
//! this crate (`tools/reference-points`, data in `tests/reference_points`). A wrong sign or factor in a term that vanishes on every
//! exact solution shows here. The kernels are compared with the same files in the GPU crate.
//!
//! **The bounds.** An answer is a sum of up to some hundred products of numbers of order one, each rounded to 1.1e-16, and inverse
//! metrics whose condition is at most about 30: differences of 1e-15 to 1e-13 of the size of the terms are rounding. The bounds stand
//! at least a factor 15 above the largest difference seen, because another compiler or processor may round elsewhere; the smallest wrong
//! version tried (tools/reference-points/README.md) differs by more than a thousand million times the bound.

#[path = "../tests/reference_points/reader.rs"]
mod reader;
use reader::{fluid as shared, grid, middle, read, Comparison, Point, GRID, GRID_GH, SPACING};

mod z4_family {
    use super::*;
    use crate::spacetime::z4c::*;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    /// Relative to the largest rate of the group (at least 1). On a grid the differences divide the rounding of the fields by the spacing
    /// squared, 16: ten times as much.
    const TOLERANCE: f64 = 2e-14;
    const F: usize = Z4C_FIELDS;
    const GROUPS: [(&str, std::ops::Range<usize>); 8] =
        [("chi", 0..1), ("metric", 1..7), ("Khat", 7..8), ("A", 8..14), ("Theta", 14..15), ("Gamma", 15..18), ("lapse", 18..19), ("shift", 19..22)];

    fn parameters(c: &Point) -> Z4cParams {
        let coefficient = if c.number("coefficient") == 1.0 { DriverCoefficient::One } else { DriverCoefficient::ThreeQuarters };
        let shift = match c.text("shift") {
            "gamma-driver" => Shift::GammaDriver { eta: c.number("eta"), coefficient },
            "harmonic" => Shift::Harmonic,
            "frozen" => Shift::Frozen,
            s => panic!("shift {s}"),
        };
        let formulation = Formulation::parse(c.text("formulation")).unwrap();
        let p = Z4cParams::default()
            .with_formulation(formulation)
            .with_damping(c.number("kappa1"), c.number("kappa2"))
            .with_damping_divided_by_lapse(c.text("by_lapse") == "1")
            .with_lapse(Lapse::parse(c.text("lapse")).unwrap())
            .with_shift(shift);
        if formulation == Formulation::Z4c { p.with_ricci_gamma(RicciGamma::parse(c.text("ricci")).unwrap()) } else { p }
    }

    fn matter(s: &Point) -> Z4cMatter {
        Z4cMatter { rho: s.values("matter")[0], s_i: s.array("matter", 1), s_ij: s.array("matter", 4), s: s.values("matter")[10] }
    }

    fn derivatives(s: &Point) -> Z4cDerivs {
        let d1 = |k: usize, f: usize| s.values("d1")[k * F + f];
        let d2 = |k: usize, l: usize, f: usize| s.values("d2")[sym6(k, l) * F + f];
        let mut d = Z4cDerivs::default();
        for k in 0..3 {
            d.dchi[k] = d1(k, Z_CHI);
            d.dkhat[k] = d1(k, Z_KHAT);
            d.dtheta[k] = d1(k, Z_THETA);
            d.dalpha[k] = d1(k, Z_ALPHA);
            d.dgt[k] = std::array::from_fn(|c| d1(k, Z_GT + c));
            d.dgam[k] = std::array::from_fn(|i| d1(k, Z_GAM + i));
            d.dbeta[k] = std::array::from_fn(|i| d1(k, Z_BETA + i));
            for l in 0..3 {
                d.ddchi[k * 3 + l] = d2(k, l, Z_CHI);
                d.ddalpha[k * 3 + l] = d2(k, l, Z_ALPHA);
                d.ddgt[k * 3 + l] = std::array::from_fn(|c| d2(k, l, Z_GT + c));
                d.ddbeta[k * 3 + l] = std::array::from_fn(|i| d2(k, l, Z_BETA + i));
            }
        }
        d
    }

    /// Every case of the file with the state it belongs to: `rhs(state, parameters)`.
    fn compare(what: &str, tolerance: f64, mut rhs: impl FnMut(&Point, &Z4cParams) -> [f64; F]) {
        let mut c = Comparison::new(what, tolerance);
        let points = read("z4.txt", 24 + 240);
        let mut state = &points[0];
        for p in &points {
            if p.name == "state" {
                state = p;
                continue;
            }
            let got = rhs(state, &parameters(p));
            let place = format!("state {} {:?}", state.text("number"), p.options);
            for (name, r) in GROUPS {
                c.group(&format!("{}/{} {name}", p.text("formulation"), p.text("ricci")), &place, &got[r.clone()], &p.values("rates")[r], 1.0);
            }
        }
        c.finish(240 * GROUPS.len());
    }

    #[test]
    fn reference_points_of_z4c_ccz4_z4cc_bssn() {
        compare("Z4 family, point functions", TOLERANCE, |s, p| {
            let u: [f64; F] = s.array("u", 0);
            let d1 = s.values("d1");
            let adv = std::array::from_fn(|f| (0..3).map(|k| u[Z_BETA + k] * d1[k * F + f]).sum());
            z4c_rhs(&u, &derivatives(s), &adv, &matter(s), p)
        });
    }

    /// The same through the grid: its differences, upwind terms and matter terms, with dissipation on (which vanishes here).
    #[test]
    fn reference_points_of_z4c_ccz4_z4cc_bssn_on_a_grid() {
        compare("Z4 family, grid", 10.0 * TOLERANCE, |s, p| {
            let mut g = Z4cGrid::new(GRID, SPACING, Z4cBoundary::Sommerfeld);
            g.raw_mut().copy_from_slice(&grid(GRID, s.values("u"), s.values("d1"), s.values("d2")));
            g.set_source(Some(std::sync::Arc::new(vec![matter(s); GRID * GRID * GRID])));
            g.rhs(p, 0.1)[middle(GRID) * F..(middle(GRID) + 1) * F].try_into().unwrap()
        });
    }
}

mod generalized_harmonic {
    use super::*;
    use crate::spacetime::gh::equations::{constraint, gauge_source_at, rhs_point, GhParams, NF};
    use crate::spacetime::gh::grid::{GhBoundary, GhGrid, GhKernel, PointDerivs};

    /// Relative to the largest rate of the group (at least 1), on a grid like that of the Z4 family.
    const TOLERANCE: f64 = 2e-13;

    #[test]
    fn reference_points_of_the_generalized_harmonic_system() {
        let mut c = Comparison::new("generalized harmonic", TOLERANCE);
        let points = read("harmonic.txt", 48);
        for (n, s) in points.iter().enumerate() {
            let x = |k: &str| s.number(k);
            let p = GhParams { gamma0: x("gamma0"), mu_l: x("mu_l"), mu_s: x("mu_s"), exponent: x("exponent"), velocity: [x("vx"), x("vy"), x("vz")] };
            let u: [f64; NF] = s.array("u", 0);
            let mut d = PointDerivs { d1: [[0.0; 32]; 3], d2: [[0.0; 12]; 6] };
            for k in 0..3 {
                d.d1[k][..NF].copy_from_slice(&s.values("d1")[k * NF..(k + 1) * NF]);
            }
            for k in 0..6 {
                d.d2[k][..10].copy_from_slice(&s.values("d2")[k * 10..(k + 1) * 10]);
            }
            let d = GhKernel::derivs(&d);
            let place = format!("point {n} {:?}", s.options);
            let want = s.values("rates");
            let mut check = |name: &str, got: &[f64], want: &[f64]| c.group(name, &place, got, want, 1.0);
            let r = rhs_point(&u, &d, &p);
            check("metric", &r[..10], &want[..10]);
            check("Q", &r[10..20], &want[10..20]);
            check("source rate", &r[20..], &want[20..]);
            check("constraint", &constraint(&u, &d, &p), s.values("constraint"));
            check("gauge source", &gauge_source_at(&u, &d, &p), s.values("source"));
            let mut g = GhGrid::new(GRID_GH, SPACING, GhBoundary::Fixed, [0.0; 3]);
            g.raw_mut().copy_from_slice(&grid(GRID_GH, &u, s.values("d1"), s.values("d2")));
            for shift_term in [false, true] {
                g.set_shift_term(shift_term);
                let r = g.rhs(&p, 0.1);
                let r = &r[middle(GRID_GH) * NF..(middle(GRID_GH) + 1) * NF];
                check("grid", &r[..20], &want[..20]);
                check("grid, source rate", &r[20..], &want[20..]);
            }
        }
        c.finish(48 * 9);
    }
}

mod scalar_gauss_bonnet {
    use super::*;
    use crate::spacetime::gh::grid::{GhBoundary, GhGrid, PointDerivs, PointKernel};
    use crate::spacetime::sgb::equations::{second_time_derivatives, system, MghParams};
    use crate::spacetime::sgb::grid::{flat, SgbKernel, NF, W};

    /// Relative to the largest rate of the group (at least 1), on a grid like that of the Z4 family.
    const TOLERANCE: f64 = 2e-13;

    #[test]
    fn reference_points_of_scalar_gauss_bonnet_gravity() {
        let mut c = Comparison::new("scalar Gauss-Bonnet", TOLERANCE);
        let points = read("gauss_bonnet.txt", 40);
        let mut on_grid = 0;
        for (n, s) in points.iter().enumerate() {
            let x = |k: &str| s.number(k);
            let params = MghParams { a_tilde: x("a_tilde"), a_hat: x("a_hat"), kappa: x("kappa"), rho: x("rho") };
            let kernel = SgbKernel { lambda: x("lambda"), params, velocity: [x("vx"), x("vy"), x("vz")] };
            let (u, want) = (s.values("u"), s.values("rates"));
            let mut d = PointDerivs { d1: [[0.0; 32]; 3], d2: [[0.0; 12]; 6] };
            for k in 0..3 {
                d.d1[k][..NF].copy_from_slice(&s.values("d1")[k * NF..(k + 1) * NF]);
            }
            for k in 0..6 {
                d.d2[k][..11].copy_from_slice(&s.values("d2")[k * 11..(k + 1) * 11]);
            }
            let place = format!("point {n} {:?}", s.options);
            let mut check = |name: &str, got: &[f64], want: &[f64]| c.group(name, &place, got, want, 1.0);
            let jet = kernel.jet(u, &d);
            let (b1, b2) = (kernel.lambda * u[W], x("b2"));
            let r = second_time_derivatives(&jet, b1, b2, &params).unwrap();
            check("metric", &r[..10], &want[11..21]);
            check("scalar", &r[10..], &want[21..22]);
            check("constraint", &system(&jet, b1, b2, &params).constraint, s.values("constraint"));
            if b2 != 0.0 {
                continue; // the kernel of the runs has β'' = 0
            }
            on_grid += 1;
            let mut r = [0.0; NF];
            kernel.rhs(u, &d, &mut r);
            check("kernel", &r, want);
            check("kernel, constraint", &kernel.constraint(u, &d), s.values("constraint"));
            let mut g = GhGrid::new(GRID_GH, SPACING, GhBoundary::Fixed, [0.0; 3]).with_fields(flat());
            g.raw_mut().copy_from_slice(&grid(GRID_GH, u, s.values("d1"), s.values("d2")));
            check("grid", &g.rhs_kernel(&kernel, 0.1)[middle(GRID_GH) * NF..(middle(GRID_GH) + 1) * NF], want);
        }
        assert_eq!(on_grid, 32);
        c.finish(40 * 3 + 32 * 3);
    }
}

mod fluid {
    use super::*;
    use crate::hydro::eos::{Eos, GammaLaw};
    use crate::hydro::fluid3d::{Atmosphere, Fluid3d, Metric};
    use crate::hydro::fluid_cells::CellFluid;
    use crate::hydro::fluid_options::FluidOptions;
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    use crate::hydro::mhd::block::Block;
    use crate::hydro::mhd::VMetric;
    use crate::spacetime::z4c::{det, inverse, Z4cMatter};
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    /// Relative to the size of the terms that are added up ([`shared::Sizes`]). Lorentz factors go up to 10 and enter as 1/(1 - v²), which loses
    /// two digits; the metrics' condition is up to 30.
    const TOLERANCE: f64 = 5e-13;
    /// Relative to the speed of light; no energy enters.
    const SPEEDS: f64 = 1e-13;

    fn metric(s: &Point) -> Metric {
        let g: [f64; 6] = s.array("metric", 0);
        Metric {
            g,
            gi: inverse(&g),
            sqrtg: det(&g).sqrt(),
            k: s.array("metric", 6),
            alpha: s.values("metric")[12],
            beta: s.array("metric", 13),
            dalpha: s.array("metric", 16),
            dbeta: std::array::from_fn(|i| s.array("metric", 19 + 3 * i)),
            dg: std::array::from_fn(|i| s.array("metric", 28 + 6 * i)),
        }
    }

    fn eleven(m: &Z4cMatter) -> [f64; 11] {
        std::array::from_fn(|k| [&[m.rho][..], &m.s_i, &m.s_ij, &[m.s]].concat()[k])
    }

    #[test]
    fn reference_points_of_the_relativistic_fluid() {
        let mut c = Comparison::new("fluid", TOLERANCE);
        let mut speeds = Comparison::new("fluid, speeds", SPEEDS);
        for (n, s) in read("fluid.txt", 60).iter().enumerate() {
            let place = format!("point {n}");
            let (m, q): (_, [f64; 5]) = (metric(s), s.array("primitives", 0));
            let eos: Eos = GammaLaw { gamma: s.number("gamma") }.into();
            let val = Atmosphere::default().valencia(&eos, 1e-300);
            let u = val.to_cons(&m, &q);
            shared::check_point(&mut c, Some(&mut speeds), s, &m.gi, &place, &u, |a| val.flux(&m, &q, a), &val.source(&m, &q, &u));
            // what the spacetime receives, on the points of a grid and from the cells of a refined box, both with this metric everywhere
            let mut g = Z4cGrid::new(9, 1.0, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|_| (m.g, m.k, m.alpha, m.beta));
            let options = || FluidOptions::new(eos, 1e-300);
            let f = Fluid3d::new(&g, options(), |_| q);
            shared::check_stress(&mut c, "", s, &place, &eleven(&f.stress_energy()[(4 * 9 + 4) * 9 + 4]));
            let f = CellFluid::new(&g, [0.0; 3], options(), |_| q);
            shared::check_stress(&mut c, " (cells)", s, &place, &eleven(&f.stress_energy_points()[(4 * 9 + 4) * 9 + 4]));
        }
        c.finish(60 * 40);
        speeds.finish(180);
    }

    #[test]
    fn reference_points_of_the_magnetised_fluid() {
        let mut c = Comparison::new("magnetised fluid", TOLERANCE);
        let mut rates = Comparison::new("vector potential", 1e-13);
        for (n, s) in read("magnetised.txt", 60).iter().enumerate() {
            let place = format!("point {n}");
            let (m, q, b): (_, [f64; 5], [f64; 3]) = (metric(s), s.array("primitives", 0), s.array("field", 0));
            let eos: Eos = GammaLaw { gamma: s.number("gamma") }.into();
            let val = Atmosphere::default().valencia(&eos, 1e-300);
            let u = val.to_cons_mhd(&m, &q, &b);
            shared::check_point(&mut c, None, s, &m.gi, &place, &u, |a| val.flux_mhd(&m, &q, &b, a), &val.source_mhd(&m, &q, &b, &u));
            shared::check_stress(&mut c, "", s, &place, &val.stress_energy_mhd(&m, &q, &b));
            // the speeds are estimates that must enclose the exact ones and stay within light's
            let light = shared::Sizes::of(s, &m.gi).light;
            for a in 0..3 {
                let (_, lm, lp) = val.flux_mhd(&m, &q, &b, a);
                let (w, l) = (&s.values("speeds")[2 * a..2 * a + 2], m.alpha * m.gi[[0, 3, 5][a]].sqrt());
                let slack = SPEEDS * light[a];
                assert!(lm <= w[0] + slack && lp >= w[1] - slack, "{place}: speeds {lm} {lp} do not enclose {w:?}");
                assert!(lm >= -m.beta[a] - l - slack && lp <= -m.beta[a] + l + slack, "{place}: speeds {lm} {lp} beyond light");
            }
            for scheme in [Reconstruction::Mc, Reconstruction::WenoZ] {
                vector_potential(&mut rates, s, &place, &m, &q, &eos, FluidScheme { reconstruction: scheme, riemann: Riemann::Hlle, positivity: false });
            }
        }
        for (n, s) in read("edges.txt", 30).iter().enumerate() {
            edge(&mut rates, s, &format!("edge {n}"));
        }
        c.finish(60 * 33);
        rates.finish(60 * 10 + 30);
    }

    /// The electric field where four states meet: the weights and speeds of the upwind formula, which cancel in a uniform state. With the MC
    /// limiter, which leaves a step as it is.
    fn edge(c: &mut Comparison, s: &Point, place: &str) {
        let scheme = FluidScheme { reconstruction: Reconstruction::Mc, riemann: Riemann::Hlle, positivity: false };
        let (m, eos): (_, Eos) = (metric(s), GammaLaw { gamma: s.number("gamma") }.into());
        let (ghost, h) = (scheme.ghost(), 0.25);
        let d = 2 * ghost + 2;
        let block_metric = vec![m; d * d * d];
        let verts = vec![VMetric { g: m.g, sqrtg: m.sqrtg, alpha: m.alpha, beta: m.beta }; (d + 1).pow(3)];
        let b = Block { dims: [d; 3], lo: [ghost; 3], hi: [d - ghost; 3], h, cells: &block_metric, verts: &verts, scheme, xi: 0.0 };
        let (mag, quadrants) = shared::edge_on_a_block(s, d, h);
        let bt = b.face_fields(&mag);
        let bc = b.cell_fields(&bt);
        let val = Atmosphere::default().valencia(&eos, 1e-300);
        let prim: Vec<[f64; 5]> = quadrants.iter().map(|q| s.array("states", 5 * q)).collect();
        let u: Vec<_> = prim.iter().zip(&bc).map(|(q, f)| val.to_cons_mhd(&m, q, f)).collect();
        let (_, km, ..) = b.rates(&val, &prim, &bc, &bt, &u, &mag, &[], &[], 0.1);
        shared::check_edge(c, s, place, &km, b.vidx([d / 2; 3]));
    }

    /// The staggered field with the same fluid, metric and B^i everywhere and A_i, Φ̃ linear in the coordinates: every difference and
    /// reconstruction is exact, so the rates are those of the equations.
    fn vector_potential(c: &mut Comparison, s: &Point, place: &str, m: &Metric, q: &[f64; 5], eos: &Eos, scheme: FluidScheme) {
        let (ghost, h) = (scheme.ghost(), 0.25);
        let d = 2 * ghost + 2;
        let block_metric = vec![*m; d * d * d];
        let verts = vec![VMetric { g: m.g, sqrtg: m.sqrtg, alpha: m.alpha, beta: m.beta }; (d + 1).pow(3)];
        let xi = s.values("potential")[16];
        let b = Block { dims: [d; 3], lo: [ghost; 3], hi: [d - ghost; 3], h, cells: &block_metric, verts: &verts, scheme, xi };
        let (mag, middle) = shared::potential_on_a_block(s.values("potential"), d, h);
        let bt = b.face_fields(&mag);
        let bc = b.cell_fields(&bt);
        let val = Atmosphere::default().valencia(eos, 1e-300);
        let u: Vec<_> = bc.iter().map(|f| val.to_cons_mhd(m, q, f)).collect();
        let prim = vec![*q; d * d * d];
        let (ku, km, ..) = b.rates(&val, &prim, &bc, &bt, &u, &mag, &[], &[], 0.1);
        shared::check_potential_rates(c, s, place, &km, middle);
        let cell = b.cidx([d / 2; 3]);
        let z = shared::Sizes::of(s, &m.gi).source;
        c.group("sources in the block", place, &ku[cell], s.values("sources"), z * 10.0);
    }
}

/// What is computed from the waves. These functions are right on the reference values, and no other test sees their factors.
mod waves {
    use super::*;
    use crate::analysis::psi4::spin_weighted_ylm;
    use crate::analysis::waveforms::{mode_list, radiated, strain};
    use crate::spacetime::cosmology::{gw, random_field};
    use std::f64::consts::PI;

    #[test]
    fn reference_values_of_waves() {
        let points = read("waves.txt", 18);
        let of = |name: &'static str| points.iter().filter(move |p| p.name == name).enumerate();
        // products of up to eight sines and cosines
        let mut c = Comparison::new("harmonics", 2e-14);
        for (n, s) in of("harmonics") {
            for (k, (l, m)) in mode_list(4).into_iter().enumerate() {
                let got = spin_weighted_ylm(-2, l, m, s.number("theta"), s.number("phi"));
                c.group(&format!("l = {l}"), &format!("point {n}, m = {m}"), &got, &s.values("values")[2 * k..2 * k + 2], 1.0);
            }
        }
        c.finish(6 * 21);
        // the packets are at least 8 widths from the ends of the series and their spectrum is zero below the cut-off (0.8 − 0.3 is four
        // widths of the spectrum's Gaussian: e⁻¹⁶ of the energy): the sum over the samples is exact to about 1e-6
        let mut c = Comparison::new("radiation", 1e-5);
        let (dt, count) = (0.25, 800);
        for (n, s) in of("radiation") {
            let list = mode_list(4);
            let mut rows = vec![vec![[0.0; 2]; list.len()]; count];
            for q in s.values("modes").chunks_exact(5) {
                let at = list.iter().position(|&(l, m)| (l as f64, m as f64) == (q[0], q[1])).unwrap();
                let (a, w, width) = (q[2], q[3], q[4]);
                let t = |i: usize| (i as f64 - count as f64 / 2.0) * dt;
                let wave = |t: f64| a * (-t * t / (2.0 * width * width)).exp();
                for (i, row) in rows.iter_mut().enumerate() {
                    // d²/dt² of e^{−iωt} e^{−t²/2s²} = [(t/s² + iω)² − 1/s²] …
                    let (x, t) = (t(i) / (width * width), t(i));
                    let (re, im) = (x * x - w * w - 1.0 / (width * width), 2.0 * x * w);
                    let (cs, sn) = ((w * t).cos(), -(w * t).sin());
                    row[at] = [wave(t) * (re * cs - im * sn), wave(t) * (re * sn + im * cs)];
                }
                let h = strain(&rows.iter().map(|r| r[at]).collect::<Vec<_>>(), dt, 0.3);
                for i in (count / 2 - 100..count / 2 + 100).step_by(7) {
                    let want = [wave(t(i)) * (w * t(i)).cos(), -wave(t(i)) * (w * t(i)).sin()];
                    c.group("strain", &format!("case {n}"), &h[i], &want, a);
                }
            }
            let (e, j) = radiated(&rows, 4, dt, 0.3);
            let want = s.values("energy");
            c.group("energy", &format!("case {n}"), &[e], want, want[0]);
            c.group("angular momentum", &format!("case {n}"), &[j], s.values("angular_momentum"), want[0]);
        }
        c.finish(16);
        // sums over 1728 points
        let mut c = Comparison::new("spectrum of a box", 1e-12);
        for (i, s) in of("spectrum") {
            let (n, length) = (s.number("points") as usize, s.number("length"));
            let field: Vec<[f64; 6]> = (0..n * n * n)
                .map(|p| {
                    let x = [p / (n * n), (p / n) % n, p % n].map(|i| i as f64 / n as f64);
                    let mut d = [0.0; 6];
                    for q in s.values("modes").chunks_exact(10) {
                        let wave = (2.0 * PI * (q[0] * x[0] + q[1] * x[1] + q[2] * x[2]) + q[3]).cos();
                        (0..6).for_each(|c| d[c] += q[4 + c] * wave);
                    }
                    d
                })
                .collect();
            let got = gw::spectrum(&field, n, length, s.number("hubble"));
            for (b, want) in s.values("omega").iter().enumerate() {
                c.group("Omega", &format!("case {i}, shell {}", b + 1), &[got[b].omega], &[*want], 0.0);
            }
        }
        c.finish(4 * 5);
    }

    /// The variance of the random field: ⟨ζ²⟩ = ∫ 𝒫_ζ d ln k, mode by mode: each mode of the box holds (2π/L)³/(4πk³) of it per unit of
    /// ln k. The mean over the 31³ − 1 modes (in pairs ±k) of |ζ_k|² over that has the statistical error √(2/modes).
    #[test]
    fn variance_of_the_random_field() {
        let spec = random_field::Lognormal { amplitude: 0.7, width: 0.8, k_star: 4.0 };
        let (n, length) = (32usize, 3.0);
        let modes = random_field::zeta_modes(&spec, n, length, 20261226);
        let (zeta, _, _) = random_field::zeta_field(&modes, n, length);
        let (mut ratio, mut count, mut total) = (0.0, 0usize, 0.0);
        for (p, z) in modes.iter().enumerate() {
            let m = [p / (n * n), (p / n) % n, p % n].map(|i| if i < n / 2 { i as f64 } else { i as f64 - n as f64 });
            if m == [0.0; 3] || m.contains(&(-(n as f64) / 2.0)) {
                continue;
            }
            let r = m.iter().map(|x| x * x).sum::<f64>().sqrt();
            let k = 2.0 * PI * r / length;
            let p_log = 0.7 / ((2.0 * PI).sqrt() * 0.8) * (-(k / 4.0).ln().powi(2) / (2.0 * 0.64)).exp();
            let of_the_mode = p_log / (4.0 * PI * r * r * r);
            let volume = length.powi(3);
            ratio += z.norm_sqr() / (volume * volume) / of_the_mode;
            total += z.norm_sqr() / (volume * volume);
            count += 1;
        }
        let ratio = ratio / count as f64;
        let variance = zeta.iter().map(|z| z * z).sum::<f64>() / zeta.len() as f64;
        println!("random field: variance over the expected one, mean of {count} modes: {ratio:.4}; field against modes: {:.1e}", variance / total - 1.0);
        assert!((ratio - 1.0).abs() < 5.0 * (2.0 / count as f64).sqrt(), "{ratio}");
        assert!((variance / total - 1.0).abs() < 1e-12);
    }
}
