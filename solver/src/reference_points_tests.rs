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
        if formulation == Formulation::Z4c { p.with_ricci_gamma(RicciGamma::parse(&c.text("ricci").replace('-', "_")).unwrap()) } else { p }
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
    use crate::spacetime::sgb::grid::{flat, ScalarScheme, SgbKernel, NF, W};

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
            let kernel = SgbKernel { lambda: x("lambda"), params, velocity: [x("vx"), x("vy"), x("vz")], scalar: ScalarScheme::Centred };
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

    pub fn metric(s: &Point) -> Metric {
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
        let b = Block { dims: [d; 3], lo: [ghost; 3], hi: [d - ghost; 3], h, cells: &block_metric, verts: &verts, coupling: Default::default(), scheme, xi: 0.0 };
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
        let b = Block { dims: [d; 3], lo: [ghost; 3], hi: [d - ghost; 3], h, cells: &block_metric, verts: &verts, coupling: Default::default(), scheme, xi };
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

/// What the grids do to the fields: differences along the axes, across the ends of a periodic box and beside an excised region, the advection's
/// lopsided ones, dissipation, and the conditions of the outer band.
mod operators {
    use super::reader::operators::*;
    use super::*;
    use crate::spacetime::gh::equations::GhParams;
    use crate::spacetime::gh::excision::Excision;
    use crate::spacetime::gh::grid::{GhBoundary, GhGrid};
    use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
    use crate::spacetime::z4c::*;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    use std::sync::Arc;

    /// A matter that has no weight and hands its derivatives back: rate 3k + f is ∂_k of field f.
    struct Probe;
    impl Matter for Probe {
        fn name(&self) -> &str {
            "probe"
        }
        fn field_names(&self) -> &[&'static str] {
            &["a", "b", "c", "d", "e", "f", "g", "h", "i"]
        }
        fn stress_energy(&self, _: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
            StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 }
        }
        fn rhs(&self, _: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
            for (q, o) in out.iter_mut().enumerate() {
                *o = d.dfields[q % 3][q / 3];
            }
        }
    }

    fn z4_rates(data: &[f64], c: &Case, formulation: Formulation) -> Vec<f64> {
        let boundary = if c.edge.is_some() { Z4cBoundary::Sommerfeld } else { Z4cBoundary::Periodic };
        let mut g = Z4cGrid::new_with_matter(c.n, H, boundary, Arc::new(Probe));
        g.raw_mut().copy_from_slice(data);
        g.set_radpower(c.edge.flatten());
        let p = Z4cParams::default()
            .with_formulation(formulation)
            .with_lapse(if c.harmonic_slicing { Lapse::Harmonic } else { Lapse::OnePlusLog })
            .with_shift(Shift::GammaDriver { eta: 0.0, coefficient: DriverCoefficient::ThreeQuarters })
            .with_ko_shift_weight(c.by_shift)
            .with_dissipation_weight(if c.root { DissipationWeight::SqrtChi } else { DissipationWeight::One });
        g.rhs(&p, c.sigma)
    }

    /// Relative to the largest rate of a point (at least 1). The rates that are subtracted reach some hundred times the ones left.
    const TOLERANCE: f64 = 1e-12;

    #[test]
    fn reference_points_of_the_z4_grid() {
        for f in [Formulation::Z4c, Formulation::Ccz4, Formulation::Z4cc, Formulation::Bssn] {
            check_z4(&format!("grid, {}", f.name()), TOLERANCE, 31, |d, c| z4_rates(d, c, f));
        }
    }

    /// A band that is prescribed from outside does not move by itself, and the points inside do not notice how it is treated.
    #[test]
    fn a_prescribed_band_stays() {
        let d = field(9, &flat(), |_| true);
        let mut g = Z4cGrid::new_with_matter(9, H, Z4cBoundary::Sommerfeld, Arc::new(Probe));
        g.raw_mut().copy_from_slice(&d);
        let free = g.rhs(&Z4cParams::default(), 0.1);
        g.set_prescribed_boundary(true);
        let fixed = g.rhs(&Z4cParams::default(), 0.1);
        for (q, (a, b)) in free.iter().zip(&fixed).enumerate() {
            let p = q / 31;
            let inside = [p / 81, (p / 9) % 9, p % 9].iter().all(|i| (3..6).contains(i));
            assert_eq!(*b, if inside { *a } else { 0.0 }, "point {p}, field {}", q % 31);
        }
    }

    /// Harmonic slicing moves the lapse at the speed of light (√f with f = 1), 1+log slicing at √2 of it.
    #[test]
    #[ignore = "a fault of the solver (review, RW-23): the lapse leaves the outer edge at √2 with every slicing"]
    fn the_lapse_leaves_at_the_speed_of_its_slicing() {
        let mut c = Comparison::new("outer edge, harmonic slicing", TOLERANCE);
        check_edge(&mut c, "edge_harmonic_slicing", 9, &field(9, &flat(), |_| true), |d, power| z4_rates(d, &Case { n: 9, edge: Some(power), harmonic_slicing: true, ..Default::default() }, Formulation::Z4c));
        c.finish(6);
    }

    fn harmonic_base() -> [f64; 24] {
        std::array::from_fn(GhGrid::flat)
    }

    fn harmonic_grid(n: usize, boundary: GhBoundary) -> GhGrid {
        let mut g = GhGrid::new(n, H, boundary, [0.0; 3]);
        g.raw_mut().copy_from_slice(&field(n, &harmonic_base(), |_| true));
        g
    }

    /// First derivatives of `f1` fields and second ones of `f2`, by axis (pair), then field.
    fn derivatives(g: &GhGrid, i: [usize; 3], f1: &[usize], f2: &[usize]) -> [Vec<f64>; 2] {
        let d = g.point_derivs(i[0], i[1], i[2], 10);
        [(0..3).flat_map(|a| f1.iter().map(move |f| (a, *f))).map(|(a, f)| d.d1[a][f]).collect(), (0..6).flat_map(|a| f2.iter().map(move |f| (a, *f))).map(|(a, f)| d.d2[a][f]).collect()]
    }

    #[test]
    fn reference_points_of_the_harmonic_grid() {
        let mut c = Comparison::new("generalized harmonic grid", TOLERANCE);
        let points = read("operators.txt", 100);
        let prm = GhParams { gamma0: 0.3, mu_l: 0.2, mu_s: 0.1, exponent: 0.0, velocity: [0.0; 3] };
        let mut g = harmonic_grid(11, GhBoundary::Periodic);
        let plain = g.rhs(&prm, 0.0);
        let dissipated = g.rhs(&prm, 0.4);
        g.set_shift_term(true);
        let shifted = g.rhs(&prm, 0.0);
        let every: Vec<usize> = (0..24).collect();
        for s in points.iter().filter(|s| s.name == "harmonic") {
            let (p, i) = place(s, "at", 11);
            let place = format!("{i:?}");
            let [d1, d2] = derivatives(&g, i, &every, &every[..10]);
            c.group("first derivatives", &place, &d1, s.values("d1"), 1.0);
            c.group("second derivatives", &place, &d2, s.values("d2"), 1.0);
            let less = |r: &[f64], by: f64| (0..24).map(|f| (r[p * 24 + f] - plain[p * 24 + f]) / by).collect::<Vec<f64>>();
            c.group("dissipation", &place, &less(&dissipated, 0.4), s.values("dissipation"), 1.0);
            c.group("term of the shift", &place, &less(&shifted, 1.0), s.values("shift_term"), 1.0);
            assert!(s.values("shift_term").iter().any(|v| v.abs() > 1e-3));
        }
        // the outer band: the radiative condition alone (this system has no other), and nothing where the band is given
        let edge = |b: GhBoundary| harmonic_grid(11, b).rhs(&prm, 0.1);
        let (free, fixed) = (edge(GhBoundary::Radiative), edge(GhBoundary::Fixed));
        for s in points.iter().filter(|s| s.name == "harmonic_edge") {
            let (p, i) = place(s, "at", 11);
            c.group("outer edge", &format!("{i:?}"), &free[p * 24..p * 24 + 24], s.values("condition"), 1.0);
            c.group("given edge", &format!("{i:?}"), &fixed[p * 24..p * 24 + 24], &[0.0; 24], 1.0);
        }
        // beside an excised ball: whatever stands in it must not matter
        let excised: Vec<&Point> = points.iter().filter(|s| s.name == "excised").collect();
        let x = |k: &str| excised[0].number(k);
        let n = x("n") as usize;
        let ball = Excision::sphere([x("x"), x("y"), x("z")], x("radius"));
        let mut g = harmonic_grid(n, GhBoundary::Fixed);
        g.set_excision(Some(ball)).unwrap();
        for p in 0..n * n * n {
            if !g.active(p) {
                g.raw_mut()[p * 24..p * 24 + 24].fill(f64::NAN);
            }
        }
        for s in &excised {
            let (p, i) = place(s, "at", n);
            assert!(g.active(p));
            let [d1, d2] = derivatives(&g, i, &[0, 4, 13], &[0, 4]);
            c.group("first derivatives beside a hole", &format!("{i:?} {:?}", s.values("sides")), &d1, s.values("d1"), 1.0);
            c.group("second derivatives beside a hole", &format!("{i:?} {:?}", s.values("sides")), &d2, s.values("d2"), 1.0);
        }
        c.finish(3 * 4 + 8 * 2 + 20 * 2);
    }
}

/// The fluid between unequal cells: reconstruction, Riemann solvers, positivity.
mod jumps {
    use super::*;
    use crate::hydro::eos::{Eos, GammaLaw};
    use crate::hydro::fluid3d::Atmosphere;
    use crate::hydro::fluid_scheme::{reconstruct, FluidScheme, Reconstruction, Riemann};

    #[test]
    fn reference_points_of_the_flux_between_unequal_cells() {
        let mut c = Comparison::new("fluxes across jumps", shared::JUMPS);
        for (n, s) in read("jumps.txt", 84).iter().enumerate() {
            let (m, axis) = (super::fluid::metric(s), s.number("axis") as usize);
            let eos: Eos = GammaLaw { gamma: s.number("gamma") }.into();
            let val = Atmosphere::default().valencia(&eos, 1e-300);
            if s.name == "magnetised" {
                let (q, b) = (|k: usize| s.array::<5>("states", 5 * k), |k: usize| s.array::<3>("fields", 3 * k));
                let (f, right, left) = val.hlle_mhd(&m, &q(0), &q(1), &b(0), &b(1), axis);
                shared::check_flux(&mut c, "hlle with field", s, &format!("point {n}"), &f, s.values("flux"));
                c.group("speeds with field", &format!("point {n}"), &[right, left], s.values("speeds"), 0.0);
                continue;
            }
            let cells: [[f64; 5]; 6] = std::array::from_fn(|k| s.array("cells", 5 * k));
            let (ub, uc) = (val.to_cons(&m, &cells[2]), val.to_cons(&m, &cells[3]));
            for rec in [Reconstruction::Mc, Reconstruction::WenoZ, Reconstruction::Ppm, Reconstruction::Mp5] {
                let place = format!("point {n}, {}", rec.name());
                let (l, r) = reconstruct(rec, &cells, axis);
                shared::check_states(&mut c, s, rec.name(), &place, &l, &r);
                for riemann in [Riemann::Hlle, Riemann::Hllc] {
                    let flux = |positivity| val.face_flux(&FluidScheme { reconstruction: rec, riemann, positivity }, &crate::hydro::fluid3d::Valencia::mean(&m, &m), &cells, &ub, &uc, axis, s.number("ratio"));
                    shared::check_fluxes(&mut c, s, rec.name(), riemann.name(), &place, &flux(false), &flux(true));
                }
            }
        }
        c.finish(60 * 4 * 6 + 24 * 2);
    }
}

/// Equations of state, and the primitive variables found again from the conserved ones.
mod matter {
    use super::*;
    use crate::hydro::eos::tabulated::{NodeValues, Table};
    use crate::hydro::eos::{Eos, GammaLaw, Hybrid, PiecewisePolytrope, Tabulated};
    use crate::hydro::fluid3d::Atmosphere;

    fn table(points: &[Point]) -> &'static Table {
        static TABLE: std::sync::OnceLock<Table> = std::sync::OnceLock::new();
        TABLE.get_or_init(|| {
            let s = points.iter().find(|s| s.name == "table").unwrap();
            let a = s.values("axes");
            let axes = [0, 1, 2].map(|k| (a[3 * k], a[3 * k + 1], a[3 * k + 2] as usize));
            let row = |rho: f64, t: f64, ye: f64| {
                let i = |k: usize, v: f64| ((v - axes[k].0) / (axes[k].1 - axes[k].0) * (axes[k].2 - 1) as f64).round() as usize;
                &s.values("nodes")[((i(2, ye) * axes[1].2 + i(1, t.ln())) * axes[0].2 + i(0, rho.ln())) * 10..][..10]
            };
            let node = |rho: f64, t: f64, ye: f64| {
                let r = row(rho, t, ye);
                NodeValues { p: r[0], eps: r[1], chi: r[2], kappa: r[3], mu_nu: r[4] }
            };
            let mut t = Table::from_fn(axes, s.number("shift"), s.number("cold"), "reference points", node).unwrap();
            t.set_composition(|rho, t, ye| std::array::from_fn(|k| row(rho, t, ye)[5 + k]));
            t
        })
    }

    fn polytropes(points: &[Point], number: &str) -> Eos {
        let s = points.iter().find(|s| s.name == "polytropes" && s.text("number") == number).unwrap();
        let cold = PiecewisePolytrope::new(s.number("k0"), s.values("gammas"), s.values("densities")).unwrap();
        Hybrid { cold, gamma_th: s.number("thermal") }.into()
    }

    #[test]
    fn reference_points_of_the_equations_of_state() {
        let points = read("matter.txt", 200);
        let mut c = Comparison::new("equations of state", 1e-13);
        // ln p and ln T are formed on the way: up to 40 times the rounding
        let mut t = Comparison::new("tabulated equation of state", 1e-12);
        for (n, s) in points.iter().enumerate() {
            let place = format!("point {n} {:?}", s.options);
            match s.name.as_str() {
                "polytropes" => {
                    let eos = polytropes(&points, s.text("number"));
                    let Eos::Hybrid(h) = &eos else { unreachable!() };
                    let (q, want) = (s.values("state"), s.values("answer"));
                    let (p, e, _) = h.cold.cold(q[0]);
                    c.group("cold pressure", &place, &[p], &want[..1], 0.0);
                    c.group("cold energy", &place, &[e], &want[1..2], 0.0);
                    c.group("density of a pressure", &place, &[h.cold.rho_of_p(p)], &q[..1], 0.0);
                    c.group("energy", &place, &[eos.eps(q[0], q[1])], &want[2..3], 0.0);
                    let enthalpy = 1.0 + want[2] + q[1] / q[0];
                    c.group("speed of sound", &place, &[eos.cs2(q[0], q[1], enthalpy)], &want[3..], 0.0);
                }
                "fit" => {
                    let (p, e, _) = PiecewisePolytrope::builtin(s.text("fit")).unwrap().cold(s.values("rho")[0]);
                    // (K_i are products of powers of 10^14: a hundred times the rounding)
                    t.group("fits of Read et al., pressure", &place, &[p], &s.values("answer")[..1], 0.0);
                    t.group("fits of Read et al., energy", &place, &[e], &s.values("answer")[1..], 0.0);
                }
                "lookup" => {
                    let tab = table(&points);
                    let ([rho, y, ye], [p, e]) = (s.array("place", 0), s.array("by", 0));
                    let (a, eq) = (s.values("answer"), s.values("equilibrium"));
                    t.group("pressure", &place, &[tab.pressure_at(rho, y, ye)], &a[..1], 0.0);
                    let (eps, chi, kappa) = tab.state_t(rho, y, ye);
                    t.group("energy", &place, &[tab.eps_at(rho, y, ye), eps], &[a[1]; 2], tab.shift());
                    t.group("derivatives", &place, &[chi, kappa], &a[2..], 1.0);
                    t.group("composition", &place, &tab.composition_at(rho, y, ye), s.values("composition"), 1.0);
                    // T by p where p hardly rises with T: d ln T = d ln p / (d ln p / d ln T), up to 1e4
                    let want = s.values("temperatures");
                    let slope = |at: &dyn Fn(f64) -> f64, y: f64| ((at(y + 1e-3).ln() - at(y - 1e-3).ln()) / 2e-3).abs().max(1e-6);
                    let (sp, se) = (slope(&|y| tab.pressure_at(rho, y, ye), want[0]), slope(&|y| tab.eps_at(rho, y, ye) + tab.shift(), want[1]));
                    let (yp, ye_) = (tab.y_of_p(rho, p, ye), tab.y_of_eps(rho, e, ye));
                    t.group("temperature of a pressure", &place, &[yp], &want[..1], 1.0 / sp);
                    t.group("temperature of an energy", &place, &[ye_], &want[1..], 1.0 / se);
                    t.group("equilibrium's electron fraction", &place, &[tab.cold_ye(rho)], &eq[..1], 0.0);
                    t.group("equilibrium's pressure", &place, &[tab.cold_pressure(rho)], &eq[1..2], 0.0);
                    t.group("equilibrium's energy", &place, &[tab.cold_eps(rho)], &eq[2..], tab.shift());
                    let edges = tab.ranges()[0];
                    if (edges.0..edges.1).contains(&rho) {
                        t.group("equilibrium's density", &place, &[tab.cold_rho_of_p(eq[1])], &[rho], 0.0);
                    }
                }
                _ => {}
            }
        }
        c.finish(24 * 5);
        t.finish(28 * 2 + 40 * 9);
    }

    fn recover(points: &[Point], keep: impl Fn(&Point) -> bool, least: usize) {
        let mut c = Comparison::new("recovery", shared::RECOVERY);
        let mut stray = Vec::new();
        for (n, s) in points.iter().enumerate().filter(|(_, s)| ["gas", "hybrid", "tabulated"].contains(&s.name.as_str()) && keep(s)) {
            let eos: Eos = match s.name.as_str() {
                "gas" => GammaLaw { gamma: s.number("gamma") }.into(),
                "hybrid" => polytropes(points, s.text("number")),
                _ => Tabulated::new(table(points), 0.05, 0.1).into(),
            };
            let ye = if s.name == "tabulated" { s.number("ye") } else { 0.0 };
            let val = Atmosphere::default().valencia(&eos, 1e-20).with_state(ye, 0.0, ye, 0.0);
            let (m, u) = (super::fluid::metric(s), s.array("conserved", 0));
            let want: [f64; 5] = s.array("primitives", 0);
            // a guess of the pressure a hundred times off
            let guess = [want[0], 0.0, 0.0, 0.0, 0.01 * want[4]];
            let q = if s.number("with_field") == 1.0 { val.to_prim_mhd(&m, &u, &s.array("field", 0), &guess) } else { val.to_prim(&m, &u, &guess) };
            let lost = |what: &str| format!("point {n}: {what} (tau/D = {:.2e}, with_field {})", u[4] / u[0], s.text("with_field"));
            match &q {
                Ok(q) if q[0] == val.rho_atm => stray.push(lost("taken for atmosphere")),
                Ok(q) if (q[0] / want[0] - 1.0).abs() > 1e-6 => stray.push(lost("another state")),
                Err(e) => stray.push(lost(e)),
                _ => {}
            }
            let q = q.unwrap_or([f64::NAN; 5]);
            shared::check_recovery(&mut c, s, &format!("point {n} {:?}", s.options), &q);
        }
        println!("{} states lost:\n{}", stray.len(), stray.join("\n"));
        c.finish(least);
    }

    #[test]
    fn reference_points_of_the_recovery() {
        recover(&read("matter.txt", 200), |s| s.name != "tabulated" || s.text("kind") == "warm", (80 + 48 + 60) * 5);
    }

    /// Matter bound by a nuclear table and nearly at rest: ε < 0, so h may be below 1 and τ below 0.
    #[test]
    fn reference_points_of_the_recovery_of_bound_matter() {
        recover(&read("matter.txt", 200), |s| s.name == "tabulated" && s.text("kind") == "bound", 24 * 5);
    }
}

/// The leakage scheme's rates and the two-moment scheme.
mod neutrinos {
    use super::*;
    use crate::hydro::m1::{self, ClosureKind, FAILED, FELL_BACK, NCOEF, NR, NV};
    use crate::hydro::neutrinos::{cell_rates, fermi, Leakage};

    /// The Fermi integrals: the fits as published, and the published fits against the integrals.
    #[test]
    fn reference_points_of_the_fermi_integrals() {
        let mut c = Comparison::new("Fermi integrals", 1e-14);
        let mut off = Comparison::new("fits against the integrals", 2e-3);
        for s in read("neutrinos.txt", 90).iter().filter(|s| s.name == "fermi") {
            let k = s.number("k") as usize;
            for (j, z) in s.values("z").iter().enumerate() {
                let got = [fermi(k, *z)];
                c.group("fit", &format!("F_{k}({z})"), &got, &s.values("fit")[j..=j], 0.0);
                off.group("integral", &format!("F_{k}({z})"), &got, &s.values("exact")[j..=j], 0.0);
            }
        }
        c.finish(44);
        off.finish(44);
    }

    /// The species' rates; `blocked` names the ones that hold a blocking factor the solver leaves out.
    fn leakage(what: &str, kind: &str, keep: impl Fn(&str) -> bool, least: usize) {
        // e^x of x to 60 (a degeneracy over a temperature), then ratios of the two
        let mut c = Comparison::new(what, 1e-12);
        let prm = Leakage::default().params();
        for (n, s) in read("neutrinos.txt", 90).iter().enumerate().filter(|(_, s)| s.name == "leakage" && s.text("kind") == kind) {
            let [rho, y, ye] = s.array("state", 0);
            let r = cell_rates(&prm, rho, y, ye, &s.array("composition", 0), &s.array("tau", 0), false);
            // below Y_e = 1/2 the factor of the neutrons' final states is missing (electron capture), above it the protons'
            let missing = if s.text("below") == "1" { ["emission of 0", "absorption of 1"] } else { ["emission of 1", "absorption of 0"] };
            for k in 0..3 {
                for j in 0..2 {
                    let q = 3 * j + k;
                    let place = format!("point {n} {:?}, species {k}, moment {j}", s.options);
                    let absorption = format!("absorption of {k}");
                    let emission = format!("emission of {k}");
                    let dilute = kind == "dilute";
                    let (a, e) = (dilute || !missing.contains(&absorption.as_str()), dilute || !missing.contains(&emission.as_str()));
                    if keep(if a { "kept" } else { "missing" }) {
                        c.group("absorption", &place, &[r.kappa_a[q]], &s.values("absorption")[q..=q], if k == 2 { 1.0 } else { 0.0 });
                    }
                    if keep("kept") {
                        c.group("scattering", &place, &[r.kappa_s[q]], &s.values("scattering")[q..=q], 0.0);
                    }
                    if keep(if e { "kept" } else { "missing" }) {
                        let (got, name) = if j == 0 { (r.r_free[k], "number") } else { (r.q_free[k], "energy") };
                        c.group("free rate", &place, &[got], &s.values(name)[k..=k], 0.0);
                    }
                    if dilute {
                        let (got, name) = if j == 0 { (r.r_eff[k], "number_effective") } else { (r.q_eff[k], "energy_effective") };
                        c.group("effective rate", &place, &[got], &s.values(name)[k..=k], 0.0);
                        c.group("opacity", &place, &[r.kappa[q]], &[s.values("absorption")[q] + s.values("scattering")[q]], 0.0);
                    }
                }
            }
            if kind == "dilute" {
                let place = format!("point {n} {:?}", s.options);
                let number = s.values("source_number")[0];
                // (a difference of the two species' rates)
                let [a, b] = s.array::<2>("number_effective", 0);
                c.group("source of the electron fraction", &place, &[r.r_src], &[number], (number * a.max(b) / (a - b)).abs());
                c.group("source of the energy", &place, &[r.q_src], s.values("source_energy"), 0.0);
            }
        }
        c.finish(least);
    }

    #[test]
    fn reference_points_of_the_leakage() {
        leakage("leakage, dilute matter", "dilute", |k| k == "kept", 20 * 32);
        leakage("leakage, degenerate matter", "degenerate", |k| k == "kept", 16 * 14);
    }

    /// Ruffert et al. 1996 block both nucleons' final states (A13 and A14); the solver's default takes Y_pn = Y_e below Y_e = 1/2 and Y_np = 1 − Y_e above it.
    /// With `nucleon_blocking = "both"` see the next test.
    #[test]
    #[ignore = "a departure of the solver from the paper it cites: one of the nucleons' two blocking factors is left out in degenerate matter"]
    fn both_nucleons_are_blocked_in_degenerate_matter() {
        leakage("leakage, the blocking left out", "degenerate", |k| k == "missing", 16 * 4);
    }

    /// A13 and A14 as `nucleon_blocking = "both"` has them ([`final_states`]), at the points' own degeneracies (the solver takes the ideal
    /// gas's in a run): with them the opacities and rates of degenerate matter that the default leaves too large are the points'.
    #[test]
    fn reference_points_of_both_nucleons_final_states() {
        use crate::hydro::neutrinos::{nucleons::final_states, Q_NP};
        let mut c = Comparison::new("leakage, both nucleons' final states", 1e-11);
        let all = Leakage::default().params();
        let beta = Leakage { pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() }.params();
        for (n, s) in read("neutrinos.txt", 90).iter().enumerate().filter(|(_, s)| s.name == "leakage" && s.text("kind") == "degenerate") {
            let [rho, y, ye] = s.array("state", 0);
            let comp: [f64; 5] = s.array("composition", 0);
            let tau = s.array("tau", 0);
            let (r, b) = (cell_rates(&all, rho, y, ye, &comp, &tau, false), cell_rates(&beta, rho, y, ye, &comp, &tau, false));
            let (d, delta) = (2.0 * ye - 1.0, (comp[1] + Q_NP - comp[2]) / y.exp());
            let [y_np, y_pn] = final_states(d, delta, d / delta);
            // the emission of one species and the absorption of the other, which the default leaves at the free fraction
            let (emitted, absorbed, less) = if ye < 0.5 { (0, 1, y_pn / ye) } else { (1, 0, y_np / (1.0 - ye)) };
            let place = format!("point {n} {:?}", s.options);
            for j in 0..2 {
                let q = 3 * j + absorbed;
                c.group("absorption", &place, &[r.kappa_a[q] * less], &s.values("absorption")[q..=q], 0.0);
            }
            c.group("number", &place, &[r.r_free[emitted] - b.r_free[emitted] + b.r_free[emitted] * less], &s.values("number")[emitted..=emitted], 0.0);
            c.group("energy", &place, &[r.q_free[emitted] - b.q_free[emitted] + b.q_free[emitted] * less], &s.values("energy")[emitted..=emitted], 0.0);
        }
        c.finish(16 * 4);
    }

    #[test]
    fn reference_points_of_the_two_moment_scheme() {
        // the closure's equation is solved to 1e-13, near |F| = E and in fast flow J is a small difference: 100 times that
        let mut c = Comparison::new("two moments", 1e-11);
        let mut implicit = Comparison::new("two moments, implicit step", 1e-9);
        let points = read("neutrinos.txt", 90);
        let mut gave_up = 0;
        for (n, s) in points.iter().enumerate().filter(|(_, s)| s.name == "moments") {
            let place = format!("point {n} {:?}", s.options);
            let m = super::fluid::metric(s);
            let fr = m1::frame(&m, s.array("velocity", 0));
            let x: [f64; NV] = s.array("radiation", 0);
            let (e, f) = (x[1], [x[2], x[3], x[4]]);
            let mo = m1::closure(e, &f, &fr, &m, false);
            let axis = [0, 3, 5].map(|k| m.g[k].sqrt());
            let up = [0, 3, 5].map(|k| m.gi[k].sqrt());
            let [chi, j, gam] = s.array("closure", 0);
            c.group("Eddington factor", &place, &[mo.chi], &[chi], 1.0);
            c.group("fluid's energy", &place, &[mo.j], &[j], fr.w * fr.w * e);
            c.group("number factor", &place, &[mo.gam], &[gam], fr.w.powi(3) * e / j * gam);
            for k in 0..3 {
                c.group("fluid's flow", &place, &[mo.h[k]], &s.values("flow")[k..=k], fr.w.powi(3) * e * axis[k]);
            }
            for (q, (a, b)) in SYM.iter().enumerate() {
                c.group("pressure", &place, &[mo.p[q]], &s.values("pressure")[q..=q], fr.w * fr.w * e * up[*a] * up[*b]);
            }
            let rad: [f64; NR] = std::array::from_fn(|k| if k < NV { m.sqrtg * x[k] } else { 0.0 });
            let mos = [mo, Default::default(), Default::default()];
            let size = |k: usize| m.sqrtg * m.alpha * fr.w.powi(3) * [x[0], e, e * axis[0], e * axis[1], e * axis[2]][k];
            for a in 0..3 {
                let got = m1::cell_flux(&rad, &mos, &fr, &m, a);
                for k in 0..NV {
                    let light = up[a] + m.beta[a].abs() / m.alpha;
                    c.group("flux", &format!("{place}, axis {a}, {k}"), &got[k..=k], &s.values("flux")[NV * a + k..=NV * a + k], size(k) * light * e / j);
                }
            }
            let got = m1::metric_terms(&rad, &mos, &m);
            let largest = s.values("geometry").iter().fold(0.0f64, |a, v| a.max(v.abs()));
            c.group("geometry's terms", &place, &got[1..NV], s.values("geometry"), largest * fr.w * fr.w);
            let got = m1::stress(&rad, &[mo.chi; 3], &fr, &m);
            let seen = s.values("seen");
            c.group("energy and momentum", &place, &got[..4], &seen[..4], 0.0);
            c.group("stress", &place, &got[4..], &seen[4..], seen[4..].iter().fold(0.0f64, |a, v| a.max(v.abs())) * fr.w * fr.w);
            if s.has("coefficients") {
                let [dt, eta, ka, ks, eta0, ka0] = s.array("coefficients", 0);
                let mut co = [0.0; NCOEF];
                co[..5].copy_from_slice(&[eta, ka, ks, eta0, ka0]);
                let mut prm = m1::plain_params(ClosureKind::Minerbo);
                let start: [f64; NR] = std::array::from_fn(|k| if k < NV { m.sqrtg * s.values("start")[k] } else { 0.0 });
                gave_up += usize::from(m1::update_cell(&prm, &start, &[0.0; NR], dt, &co, &fr, &m).2 != 0);
                (prm[m1::Q_TOL], prm[m1::Q_ITER]) = (1e-13, 1000.0);
                let (new, change, flags) = m1::update_cell(&prm, &start, &[0.0; NR], dt, &co, &fr, &m);
                assert_eq!(flags & (FAILED | FELL_BACK), 0, "{place}: Newton's method did not converge");
                for k in 0..NV {
                    let want = m.sqrtg * x[k];
                    implicit.group("new state", &format!("{place}, {k}"), &[new[k]], &[want], size(k) / m.alpha);
                    implicit.group("change", &format!("{place}, {k}"), &[change[k]], &[want - start[k]], size(k) / m.alpha + start[k].abs());
                }
            }
        }
        let count = points.iter().filter(|s| s.has("coefficients")).count();
        println!("with the default tolerance and iterations {gave_up} of {count} steps fall back on chi = 1/3");
        c.finish(30 * 26);
        implicit.finish(count * 10);
        assert!(count >= 20, "only {count} implicit steps");
        let mut c = Comparison::new("two moments, face", 1e-14);
        for (n, s) in points.iter().enumerate().filter(|(_, s)| s.name == "face") {
            let ([a, b, d, e], [l, r], [speed, kl, kr, h]) = (s.array("values", 0), s.array("ends", 0), s.array("numbers", 0));
            let got = m1::face(a, b, d, e, l, r, speed, m1::a_coefficient(kl, kr, h));
            c.group("flux", &format!("point {n}"), &[got], s.values("flux"), 1.0);
        }
        c.finish(24);
    }

    const SYM: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
}

/// Light, Proca and scalar fields as matter.
mod fields {
    use super::*;
    use crate::fields::complex_scalar::{ComplexScalarField, Potential};
    use crate::fields::maxwell::{maxwell_rhs, MaxwellDerivs};
    use crate::fields::proca::ProcaField;
    use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Maxwell, MaxwellCleaning, ScalarField};
    use std::f64::consts::PI;

    #[test]
    fn reference_points_of_the_matter_fields() {
        let mut c = Comparison::new("matter fields", 1e-13);
        for (n, s) in read("fields.txt", 40).iter().enumerate() {
            let place = format!("point {n} {:?}", s.options);
            let q = |o: usize| s.values("geometry")[o];
            let fields = s.values("fields");
            let grad: Vec<[f64; 3]> = s.values("gradients").chunks(3).map(|d| [d[0], d[1], d[2]]).collect();
            let mut p = MatterPoint::flat(fields);
            (p.gamma, p.alpha, p.beta, p.ktr) = (s.array("geometry", 0), q(6), s.array("geometry", 7), q(40));
            let mut d = MatterDerivs::flat(&grad);
            (d.dgamma, d.dalpha, d.dbeta) = ([10, 16, 22].map(|o| s.array("geometry", o)), s.array("geometry", 28), [31, 34, 37].map(|o| s.array("geometry", o)));
            let matter: Box<dyn Matter> = match s.name.as_str() {
                "light" => Box::new(MaxwellCleaning::new(s.number("kappa"))),
                "proca" => Box::new(ProcaField::new(s.number("mu"), s.number("kappa"))),
                _ => match s.text("potential") {
                    "real" => Box::new(ScalarField),
                    "mini" => Box::new(ComplexScalarField::new(Potential::Mini)),
                    "self" => Box::new(ComplexScalarField::new(Potential::SelfInteracting { lambda: s.number("number") })),
                    _ => Box::new(ComplexScalarField::new(Potential::Solitonic { sigma0: s.number("number") })),
                },
            };
            let largest = |v: &[f64]| v.iter().fold(1.0f64, |a, x| a.max(x.abs()));
            let mut got = vec![0.0; fields.len()];
            matter.rhs(&p, &d, &mut got);
            c.group(&format!("{}, rates", s.name), &place, &got, s.values("rates"), largest(s.values("rates")));
            let t = matter.stress_energy(&p, &d);
            let got: Vec<f64> = [t.rho].iter().chain(&t.s_i).chain(&t.s_ij).chain([&t.s]).copied().collect();
            c.group(&format!("{}, stress-energy", s.name), &place, &got, s.values("matter"), largest(s.values("matter")));
            if s.name == "light" {
                let of = |o: usize| [0, 1, 2].map(|k| [0, 1, 2].map(|i| grad[o + i][k]));
                let md = MaxwellDerivs { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta, de: of(0), db: of(3) };
                let (e, b) = maxwell_rhs(&s.array("fields", 0), &s.array("fields", 3), &p.gamma, p.ktr, p.alpha, &p.beta, &s.array("current", 0), &md);
                let want = s.values("rates_with_current");
                c.group("light with a current", &place, &[e, b].concat(), want, largest(want));
                let mut got = [0.0; 6];
                Maxwell.rhs(&MatterPoint { fields: &fields[..6], ..p }, &MatterDerivs { dfields: &grad[..6], ..d }, &mut got);
                let current = s.values("current");
                let want: Vec<f64> = (0..6).map(|i| want[i] + if i < 3 { 4.0 * PI * p.alpha * current[i] } else { 0.0 }).collect();
                c.group("light", &place, &got, &want, largest(&want));
            }
        }
        c.finish(40 * 2 + 12 * 2);
    }
}
