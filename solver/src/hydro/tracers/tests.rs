use super::*;
use crate::run::output::RunOutput;
use crate::run::runner::{run, run_with, RunOptions};
use std::cell::Cell;

const FLAT: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];

/// A field given by a formula of (t, x), inside the cube |x_a| < `half`.
struct Analytic<F: Fn(f64, [f64; 3]) -> TracerSample> {
    t: Cell<f64>,
    half: f64,
    f: F,
}

impl<F: Fn(f64, [f64; 3]) -> TracerSample> FluidField for Analytic<F> {
    fn probe(&self, x: [f64; 3]) -> Probe {
        if x.iter().any(|v| v.abs() >= self.half) {
            return Probe::Outside;
        }
        Probe::Fluid((self.f)(self.t.get(), x))
    }
    fn mass_cells(&self, _: f64) -> Vec<MassCell> {
        Vec::new()
    }
    fn rho_atm(&self) -> f64 {
        1e-10
    }
}

fn flow(v: [f64; 3], alpha: f64, beta: [f64; 3]) -> TracerSample {
    TracerSample { rho: 1e-3, eps: 0.01, p: 1e-5, v, alpha, beta, g: FLAT }
}

fn observer(positions: Vec<[f64; 3]>) -> TracerObserver {
    TracerObserver { name: "tracers".into(), spec: TracerSpec { placement: Placement::Positions(positions), integrate_every: 1, criterion: UnboundCriterion::Bernoulli }, tracers: Vec::new(), mass_per_tracer: f64::NAN, dt: 0.1, placed: false }
}

/// Run the observer on `field` from t = 0 to `t_end` in `n` steps (the field's time set before each step).
fn integrate<F: Fn(f64, [f64; 3]) -> TracerSample>(field: &Analytic<F>, ob: &mut TracerObserver, t_end: f64, n: usize) {
    let mut out = RunOutput::new();
    let dt = t_end / n as f64;
    let mut next = 0.0;
    for s in 0..=n {
        field.t.set(s as f64 * dt);
        ob.dt = dt;
        ob.at_step(field, s, s as f64 * dt, &mut next, 1e9, 0.0, &mut out).unwrap();
    }
}

/// A uniformly moving fluid with a lapse and a shift: dx/dt = αv − β is constant, which Heun's method and the
/// trilinear interpolation reproduce to round-off; a tracer that reaches the edge is flagged and stops.
#[test]
fn uniform_flow_is_exact() {
    let (v, alpha, beta) = ([0.3, 0.2, -0.1], 0.8, [0.1, 0.0, 0.05]);
    let field = Analytic { t: Cell::new(0.0), half: 10.0, f: move |_, _| flow(v, alpha, beta) };
    let mut ob = observer(vec![[0.0; 3]]);
    integrate(&field, &mut ob, 5.0, 50);
    let vel = [alpha * v[0] - beta[0], alpha * v[1] - beta[1], alpha * v[2] - beta[2]];
    let err = (0..3).map(|a| (ob.tracers[0].x[a] - 5.0 * vel[a]).abs()).fold(0.0, f64::max);
    println!("uniform flow: position error after t = 5: {err:.2e}");
    assert!(err < 1e-13, "{err}");
    assert_eq!(ob.tracers[0].status, 0);
    // one starting 0.1 from the edge at x = 10, moving at +0.14, leaves the grid near t = 0.7: flagged, stopped
    let mut ob2 = observer(vec![[9.9, 0.0, 0.0]]);
    integrate(&field, &mut ob2, 5.0, 50);
    assert_eq!(ob2.tracers[0].status, 1);
    assert!(ob2.tracers[0].x[0] < 10.0 && ob2.tracers[0].x[0] > 9.9);
}

/// A tracer entering an excised region (here x > 5) is flagged with status 2 and stops; one the region grows over
/// (the horizon found later) too.
#[test]
fn entering_the_excised_region_stops_a_tracer() {
    struct Hole(Cell<f64>);
    impl FluidField for Hole {
        fn probe(&self, x: [f64; 3]) -> Probe {
            if x[0] > self.0.get() { Probe::Excised } else { Probe::Fluid(flow([0.5, 0.0, 0.0], 1.0, [0.0; 3])) }
        }
        fn mass_cells(&self, _: f64) -> Vec<MassCell> {
            Vec::new()
        }
        fn rho_atm(&self) -> f64 {
            1e-10
        }
    }
    let field = Hole(Cell::new(5.0));
    let mut ob = observer(vec![[4.0, 0.0, 0.0], [-4.0, 0.0, 0.0]]);
    let mut out = RunOutput::new();
    let mut next = 0.0;
    for s in 0..=40 {
        if s == 30 {
            field.0.set(-10.0);
        }
        ob.at_step(&field, s, s as f64 * 0.1, &mut next, 1.0, 0.0, &mut out).unwrap();
    }
    assert_eq!(ob.tracers[0].status, 2);
    assert!(ob.tracers[0].x[0] <= 5.0 && ob.tracers[0].x[0] > 4.9, "{:?}", ob.tracers[0].x);
    assert_eq!(ob.tracers[1].status, 2);
    let sum = out.series("tracers").unwrap();
    assert_eq!(sum.rows.len(), 5);
    // moving, left, excised at t = 0 … 4: the first reaches x = 5 at t = 2, the region covers the second at t = 3
    assert_eq!(sum.rows.iter().map(|r| [r[1], r[2], r[3]]).collect::<Vec<_>>(), [[2.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 2.0], [0.0, 0.0, 2.0]]);
}

/// Rigid rotation, v = Ω × x (flat space): the streamlines are circles. After one revolution the error falls as
/// Δ² (Heun's method is second order).
#[test]
fn rotation_follows_circles_to_second_order() {
    let omega = 0.2;
    let field = Analytic { t: Cell::new(0.0), half: 10.0, f: move |_, x: [f64; 3]| flow([-omega * x[1], omega * x[0], 0.0], 1.0, [0.0; 3]) };
    let period = 2.0 * std::f64::consts::PI / omega;
    let mut errs = Vec::new();
    for n in [50, 100, 200, 400] {
        let mut ob = observer(vec![[5.0, 0.0, 1.0]]);
        integrate(&field, &mut ob, period, n);
        let x = ob.tracers[0].x;
        errs.push(((x[0] - 5.0).powi(2) + x[1].powi(2) + (x[2] - 1.0).powi(2)).sqrt());
    }
    let ratios: Vec<f64> = errs.windows(2).map(|w| w[0] / w[1]).collect();
    println!("rotation: error after one revolution {:?} for 50 … 400 steps; ratios {ratios:.3?}", errs.iter().map(|e| format!("{e:.3e}")).collect::<Vec<_>>());
    assert!(ratios.iter().all(|r| (r - 4.0).abs() < 0.1), "{ratios:?}");
    assert!(errs[3] < 2e-3);
}

/// A flow that changes in time, dx/dt = cos t: the corrector reads the field at the new time (x = sin t),
/// second order.
#[test]
fn time_dependent_flow_to_second_order() {
    let field = Analytic { t: Cell::new(0.0), half: 10.0, f: |t: f64, _| flow([t.cos(), 0.0, 0.0], 1.0, [0.0; 3]) };
    let mut errs = Vec::new();
    for n in [20, 40, 80] {
        let mut ob = observer(vec![[0.0; 3]]);
        integrate(&field, &mut ob, 3.0, n);
        errs.push((ob.tracers[0].x[0] - 3f64.sin()).abs());
    }
    println!("dx/dt = cos t: error at t = 3 {:?}", errs.iter().map(|e| format!("{e:.3e}")).collect::<Vec<_>>());
    assert!(errs.windows(2).all(|w| (w[0] / w[1] - 4.0).abs() < 0.3), "{errs:?}");
}

/// An expanding shell: −u_t and −h u_t against their exact values, and the two criteria. A fast cold shell
/// (v = 0.5, α = 0.9) is unbound by both; a slow hot one (v = 0.2, α = 0.9, h = 1.2) only by Bernoulli; a slow cold
/// one by neither. With a shift: u_t = W(−α + β^i v_i).
#[test]
fn unbound_criteria_on_an_expanding_shell() {
    let radial = |x: [f64; 3], v: f64| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        x.map(|c| v * c / r)
    };
    let x = [3.0, 4.0, 0.0];
    let cases = [(0.5, 0.0, true, true), (0.2, 0.2 / 3.0, false, true), (0.2, 0.0, false, false)];
    for (v, eps_over, geodesic, bernoulli) in cases {
        // h = 1 + ε + p/ρ = 1 + Γε with Γ = 2: ε chosen to give h − 1 = 3 eps_over
        let s = TracerSample { rho: 1e-4, eps: eps_over, p: 1e-4 * eps_over, v: radial(x, v), alpha: 0.9, beta: [0.0; 3], g: FLAT };
        let w = 1.0 / (1.0 - v * v).sqrt();
        assert!((s.minus_u_t() - 0.9 * w).abs() < 1e-15);
        assert!((s.bernoulli() - (1.0 + 2.0 * eps_over) * 0.9 * w).abs() < 1e-15);
        let mut ob = observer(vec![]);
        assert_eq!(ob.unbound(&s), bernoulli, "v {v}: −h u_t = {}", s.bernoulli());
        ob.spec.criterion = UnboundCriterion::Geodesic;
        assert_eq!(ob.unbound(&s), geodesic, "v {v}: −u_t = {}", s.minus_u_t());
        println!("shell v = {v}, h = {:.3}: −u_t = {:.4}, −h u_t = {:.4}; unbound: geodesic {geodesic}, Bernoulli {bernoulli}", s.enthalpy(), s.minus_u_t(), s.bernoulli());
    }
    // a shift along the motion lowers −u_t: −u_t = W(α − β^i v_i)
    let s = TracerSample { rho: 1e-4, eps: 0.0, p: 0.0, v: [0.3, 0.0, 0.0], alpha: 1.0, beta: [0.1, 0.0, 0.0], g: FLAT };
    assert!((s.minus_u_t() - (1.0 - 0.03) / (1.0f64 - 0.09).sqrt()).abs() < 1e-15);
}

#[test]
fn run_file_keys() {
    let spec = |extra: &str| {
        let t = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"tracers\"\nevery = 1.0\n{extra}\n");
        crate::run::runfile::parse(&t).and_then(|rf| {
            crate::run::runner::validate(&rf)?;
            TracerSpec::parse(&rf.observe[0]).map_err(crate::Error::from)
        })
    };
    assert_eq!(spec("count = 10").unwrap().placement, Placement::Mass { count: 10, rho_min: None });
    assert_eq!(spec("positions = [[1.0, 0, 0]]\nunbound = \"geodesic\"\nintegrate_every_steps = 2").unwrap(), TracerSpec { placement: Placement::Positions(vec![[1.0, 0.0, 0.0]]), integrate_every: 2, criterion: UnboundCriterion::Geodesic });
    assert_eq!(
        spec("points = [3, 1, 1]\nbox_min = [-1, 0, 0]\nbox_max = [1, 0, 0]").unwrap().placement,
        Placement::Lattice { min: [-1.0, 0.0, 0.0], max: [1.0, 0.0, 0.0], points: [3, 1, 1], rho_min: None }
    );
    assert!(spec("").unwrap_err().contains("give one of"));
    assert!(spec("count = 10\npositions = [[0, 0, 0]]").unwrap_err().contains("give one of"));
    assert!(spec("count = 0").unwrap_err().contains("count"));
    assert!(spec("count = 3\ncolour = 1").unwrap_err().contains("unknown key 'colour'"));
    assert!(spec("count = 3\nunbound = \"energy\"").unwrap_err().contains("bernoulli"));
    assert!(spec("points = [3, 3, 3]").unwrap_err().contains("box_min"));
    // tracers need a fluid
    let vac = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 21\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"tracers\"\nevery = 1.0\ncount = 3\n";
    let rf = crate::run::runfile::parse(vac).unwrap();
    assert!(run(&rf, "x", &std::env::temp_dir(), &[], |_| {}).unwrap_err().contains("ride on a fluid"));
}

fn bits(s: &crate::run::output::Series) -> Vec<u64> {
    s.rows.iter().flatten().map(|v| v.to_bits()).collect()
}

/// The largest distance of a tracer from where it started, over its rows.
fn max_drift(o: &RunOutput, prefix: &str) -> (usize, f64) {
    let mut n = 0;
    let mut m = 0.0f64;
    for (name, s) in o.all_series() {
        if !name.starts_with(&format!("{prefix}_")) {
            continue;
        }
        n += 1;
        let r0 = &s.rows[0];
        for r in &s.rows {
            m = m.max(((r[1] - r0[1]).powi(2) + (r[2] - r0[2]).powi(2) + (r[3] - r0[3]).powi(2)).sqrt());
        }
    }
    (n, m)
}

const STAR: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 41
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[evolution]
t_end = 2.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "tracers"
every = 0.25
count = 20
"#;

/// A static TOV star (one level, the vertex-centred fluid): tracers placed by rest mass stay where they are, to
/// the size of the star's numerical velocities; with the spacetime evolved too (Z4c, the gamma-driver shift
/// growing from zero) they move a little more. Stopped and resumed, the histories are computationally equivalent
/// (identical to the last bit).
#[test]
fn tracers_in_a_static_star_stay_put() {
    let base = std::env::temp_dir().join(format!("nr_tracers_star_{}", std::process::id()));
    for cowling in [true, false] {
        let text = if cowling { STAR.to_string() } else { STAR.replace("cowling = true\n", "[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n") };
        let rf = crate::run::runfile::parse(&text).unwrap();
        let (a, b) = (base.join(format!("a{cowling}")), base.join(format!("b{cowling}")));
        run(&rf, "star", &a, &[], |_| {}).unwrap();
        let o = RunOutput::read(&a.join("star.h5")).unwrap();
        let (n, drift) = max_drift(&o, "tracers");
        let sum = o.series("tracers").unwrap();
        let first = o.series("tracers_0001").unwrap();
        println!(
            "static star ({}): {n} tracers, {} rows, largest displacement by t = 2: {drift:.2e}; tracer 1 at {:?}, ρ {:.4e}, −h u_t {:.4}; {}",
            if cowling { "Cowling" } else { "coupled" },
            first.rows.len(),
            &first.rows[0][1..4],
            first.rows[0][4],
            first.rows[0][10],
            o.attr("tracers_tracers").unwrap()
        );
        assert_eq!(n, 20);
        assert_eq!(first.rows.len(), 9);
        // each tracer moves no further than the fluid's own (numerical) velocity at it takes it: |Δx| ≤ t max|αv − β|,
        // with α < 1 and, in Cowling, β = 0
        let mut vfl = 0.0f64;
        for k in 0..n {
            let s = o.series(&format!("tracers_{:04}", k + 1)).unwrap();
            let (r0, r1) = (&s.rows[0], s.rows.last().unwrap());
            let d = ((r1[1] - r0[1]).powi(2) + (r1[2] - r0[2]).powi(2) + (r1[3] - r0[3]).powi(2)).sqrt();
            let vmax = s.rows.iter().map(|r| (r[6] * r[6] + r[7] * r[7] + r[8] * r[8]).sqrt()).fold(0.0, f64::max);
            vfl = vfl.max(vmax);
            if cowling {
                assert!(d <= 2.0 * vmax, "tracer {}: moved {d:.3e}, largest |v| {vmax:.3e}", k + 1);
            }
        }
        println!("  largest |v| of the fluid at the tracers: {vfl:.2e}; displacement {drift:.6e}; {}", o.attr("star").unwrap());
        assert!(drift < 2e-3, "{drift}");
        // bound and moving, all of them
        assert!(sum.rows.iter().all(|r| r[1] == 20.0 && r[4] == 0.0), "{:?}", sum.rows);
        // the mass per tracer is the rest mass above 100 ρ_atm over 20
        let m = o.series("fluid").unwrap().rows[0][3];
        let per: f64 = o.attr("tracers_tracers").unwrap().split("rest mass, ").nth(1).unwrap().split(' ').next().unwrap().parse().unwrap();
        assert!((per * 20.0 / m - 1.0).abs() < 1e-3, "{per} × 20 against {m}");
        // stop and resume
        run_with(&rf, "star", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(7), ..Default::default() }, |_| {}).unwrap();
        run(&rf, "star", &b, &[], |_| {}).unwrap();
        let ob = RunOutput::read(&b.join("star.h5")).unwrap();
        for (name, s) in o.all_series() {
            assert_eq!(bits(s), bits(ob.series(name).unwrap()), "{name} differs after a resume");
        }
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// A boosted star on refined levels (the cell-centred fluid, coupled to Z4c, the boxes following it): the tracers'
/// mean position moves with the star's centre of rest mass. Stopped and resumed, the histories are
/// computationally equivalent.
#[test]
fn tracers_move_with_a_boosted_star() {
    let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 33
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [0.0, 0.0, 0.0]
velocity = [0.2, 0.0, 0.0]
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 4.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "tracers"
every = 1.0
count = 40
"#;
    let rf = crate::run::runfile::parse(text).unwrap();
    let base = std::env::temp_dir().join(format!("nr_tracers_boost_{}", std::process::id()));
    let (a, b) = (base.join("a"), base.join("b"));
    run(&rf, "boost", &a, &[], |_| {}).unwrap();
    let o = RunOutput::read(&a.join("boost.h5")).unwrap();
    let tr = o.series("track").unwrap();
    let mut mean = vec![[0.0f64; 3]; tr.rows.len()];
    let mut n = 0;
    for (name, s) in o.all_series() {
        if name.starts_with("tracers_") {
            n += 1;
            for (k, r) in s.rows.iter().enumerate() {
                for a in 0..3 {
                    mean[k][a] += r[1 + a];
                }
            }
        }
    }
    for m in &mut mean {
        *m = m.map(|v| v / n as f64);
    }
    for (k, r) in tr.rows.iter().enumerate() {
        println!("boosted star t = {}: centre of rest mass {:.4?}, tracers' mean {:.4?}", r[0], &r[1..4], mean[k]);
    }
    let (c0, c1) = (tr.rows[0][1], tr.rows.last().unwrap()[1]);
    let (m0, m1) = (mean[0][0], mean.last().unwrap()[0]);
    println!("boosted star: the centre moved {:.4}, the tracers' mean {:.4}", c1 - c0, m1 - m0);
    assert_eq!(n, 40);
    assert!(c1 - c0 > 0.3, "the star moved {}", c1 - c0);
    assert!(((m1 - m0) / (c1 - c0) - 1.0).abs() < 0.1, "{} against {}", m1 - m0, c1 - c0);
    // across the motion the mean stays where it was (the mean itself is that of 40 samples of the star, so it lies
    // within a few tenths of the centre)
    for a in 1..3 {
        assert!((mean.last().unwrap()[a] - mean[0][a]).abs() < 0.01, "{mean:?}");
    }
    // stop and resume
    run_with(&rf, "boost", &b, &[], &RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(9), ..Default::default() }, |_| {}).unwrap();
    run(&rf, "boost", &b, &[], |_| {}).unwrap();
    let ob = RunOutput::read(&b.join("boost.h5")).unwrap();
    for (name, s) in o.all_series() {
        assert_eq!(bits(s), bits(ob.series(name).unwrap()), "{name} differs after a resume");
    }
    let _ = std::fs::remove_dir_all(&base);
}

/// ε follows the fluid's equation of state (roadmap 5e): the Γ-law's p/((Γ − 1)ρ), computationally equivalent, the
/// hybrid's cold part plus the thermal one; and h_∞ = 1 for the hybrid too: the cold enthalpy 1 + ε_cold + p_cold/ρ
/// tends to 1 as ρ → 0 (a_0 = 0), so the Bernoulli threshold −h u_t > 1 is the same for both.
#[test]
fn specific_energy_follows_the_equation_of_state() {
    use crate::hydro::eos::{Eos, Hybrid, PiecewisePolytrope};
    use crate::hydro::eos::GammaLaw;
    let g = Eos::GammaLaw(GammaLaw { gamma: 2.0 });
    for (rho, p) in [(1.28e-3, 1.6e-4), (3e-7, 1e-12)] {
        assert_eq!(specific_energy(&g, rho, p).to_bits(), (p / ((2.0 - 1.0) * rho)).to_bits());
    }
    let cold = PiecewisePolytrope::builtin("sly").unwrap();
    let h = Eos::Hybrid(Hybrid { cold, gamma_th: 1.75 });
    for rho in [1e-12, 1e-8, 1e-4, 1.45e-3] {
        let (pc, ec, _) = cold.cold(rho);
        assert_eq!(specific_energy(&h, rho, pc), ec);
        let hot = specific_energy(&h, rho, 2.0 * pc);
        assert!((hot - (ec + pc / (0.75 * rho))).abs() <= 1e-14 * hot, "{rho}: {hot}");
    }
    // the cold enthalpy falls to 1 as ρ → 0 (as ρ^(Γ₀−1), Γ₀ ≈ 1.58 for SLy's outer crust): no constant left over
    let h_cold = |rho: f64| {
        let (pc, ec, _) = cold.cold(rho);
        1.0 + ec + pc / rho
    };
    let (a, b) = (h_cold(1e-14) - 1.0, h_cold(1e-20) - 1.0);
    assert!(a > 0.0 && b > 0.0 && b < 1e-8 && b < 1e-3 * a, "cold enthalpy at low density: 1 + {a:e}, 1 + {b:e}");
}

#[test]
fn the_metric_has_the_floor_of_chi() {
    let mut g = Z4cGrid::new(9, 0.5, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
    let at = g.index(4, 4, 4);
    for (chi, taken) in [(-1e-5, 1e-6), (0.0, 1e-6), (2e-6, 2e-6)] {
        g.raw_mut()[at + Z_CHI] = chi;
        assert_eq!(metric_at(&g, 4, 4, 4)[4], g.raw()[at + Z_GT] / taken);
    }
}
