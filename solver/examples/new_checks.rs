//! The programs of `verification/new-checks-0.16`: prints numbers, judges nothing (that is `judge.py`).
//!
//!     new_checks laws NAME…                        # cold matter laws of Read et al. 2009: greatest mass, radius at 1.4 solar masses
//!     new_checks gauge AMPLITUDE RHO T_END EVERY   # gauge wave, generalized harmonic, dissipation 0.1, gamma0 1: errors of g_xx
//!     new_checks gauge AMPLITUDE RHO T_END EVERY DIVISOR DISSIPATION GAMMA0 [ORDER]   # the same with a time step divided by DIVISOR; ORDER 4 or 6
//!     new_checks gh_order_cost POINTS PAIRS        # time of a step on a periodic box of POINTS^3, sixth order over fourth, PAIRS times
//!     new_checks series FILE SERIES                # one series of a run's output, as CSV
use roemer_core::hydro::{
    eos::{LENGTH_UNIT_CGS, PiecewisePolytrope},
    fluid3d::Tov,
};
use roemer_core::run::output::RunOutput;
use roemer_core::spacetime::gh::{
    GhGrid, GhParams,
    data::{GaugeWave, Spacetime, fields},
    equations::G,
    testbeds::{GhTestbed, initial_grid},
};

fn laws(names: &[String]) {
    println!("law,m_max,rho_c_max,m_14,r_14_km");
    for name in names {
        let eos = PiecewisePolytrope::builtin(name).unwrap();
        let mass = |rho: f64| Tov::solve_cold(&eos, rho).mass;
        // the first maximum of the sequence: steps of 2 %, then golden sections
        let mut top = 4e-4;
        while mass(top * 1.02) > mass(top) {
            top *= 1.02;
            assert!(top < 2e-2, "{name}: no greatest mass below rho_c = 0.02");
        }
        let (mut a, mut b) = ((top / 1.03f64).ln(), (top * 1.03f64).ln());
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..30 {
            let (c, d) = (b - g * (b - a), a + g * (b - a));
            if mass(c.exp()) > mass(d.exp()) {
                b = d
            } else {
                a = c
            }
        }
        let top = (0.5 * (a + b)).exp();
        let (mut lo, mut hi) = (1e-4f64, top);
        for _ in 0..45 {
            let mid = (lo * hi).sqrt();
            if mass(mid) < 1.4 { lo = mid } else { hi = mid }
        }
        let star = Tov::solve_cold(&eos, (lo * hi).sqrt());
        println!(
            "{name},{:.6},{top:.6e},{:.8},{:.6}",
            mass(top),
            star.mass,
            star.radius * LENGTH_UNIT_CGS / 1e5
        );
    }
}

fn row(g: &GhGrid, amplitude: f64, t: f64) {
    let (exact, n) = (GaugeWave { amplitude }, g.dims()[0]);
    let (mut largest, mut squares, mut mean_yy) = (0.0f64, 0.0, 0.0);
    for ix in 0..n {
        let e = g.at(ix, 0, 0)[G + 4] - exact.metric(t, g.point(ix, 0, 0))[4];
        largest = largest.max(e.abs());
        squares += e * e;
        mean_yy += g.at(ix, 0, 0)[G + 7] / n as f64;
    }
    println!(
        "{t},{largest:.10e},{:.10e},{:.12}",
        (squares / n as f64).sqrt(),
        mean_yy
    );
}

/// Whether ORDER asks for differences of sixth order.
fn sixth(order: &str) -> bool {
    match order {
        "4" => false,
        "6" => true,
        _ => panic!("the order is 4 or 6, not {order}"),
    }
}

/// `parts`: what the time step is divided by, the dissipation and γ₀ (check 8: 1, 0.1, 1).
fn gauge(amplitude: f64, rho: usize, t_end: f64, every: f64, parts: [f64; 3], sixth_order: bool) {
    let p = GhParams {
        gamma0: parts[2],
        ..GhParams::default()
    };
    let mut g = initial_grid(GhTestbed::GaugeWave { amplitude }, rho);
    g.set_sixth_order(sixth_order).unwrap();
    let dt = 0.25 / (50 * rho) as f64 / parts[0];
    let per_row = (every / dt).round() as usize;
    println!("t,linf_gxx,l2_gxx,mean_gyy");
    row(&g, amplitude, 0.0);
    for k in 1..=(t_end / every).round() as usize {
        (0..per_row).for_each(|_| g.step_rk4(dt, &p, parts[1]));
        let t = (k * per_row) as f64 * dt;
        if !g.finite() {
            println!("# not finite at t = {t}");
            return;
        }
        row(&g, amplitude, t);
    }
}

/// One step with each order in turn, `pairs` times; the order that goes first changes from pair to pair.
fn gh_order_cost(points: usize, pairs: usize) {
    assert!(points > 0 && pairs > 0, "at least one point and one pair");
    let (p, exact) = (
        GhParams {
            gamma0: 1.0,
            ..GhParams::default()
        },
        GaugeWave { amplitude: 0.1 },
    );
    let h = 1.0 / points as f64;
    let mut grids = [false, true].map(|on| {
        let mut g = GhGrid::new_box([points; 3], h);
        g.fill(|x| fields(&exact, 0.0, x));
        g.set_sixth_order(on).unwrap();
        g
    });
    let mut step = |k: usize| {
        let begin = std::time::Instant::now();
        grids[k].step_rk4(0.25 * h, &p, 0.1);
        begin.elapsed().as_secs_f64()
    };
    // one step each that does not count
    (0..2).for_each(|k| {
        step(k);
    });
    println!("pair,fourth_s,sixth_s,ratio");
    let mut ratios = Vec::new();
    for pair in 0..pairs {
        let mut seconds = [0.0; 2];
        for k in [pair % 2, 1 - pair % 2] {
            seconds[k] = step(k);
        }
        let ratio = seconds[1] / seconds[0];
        println!("{pair},{:.6},{:.6},{ratio:.4}", seconds[0], seconds[1]);
        ratios.push(ratio);
    }
    ratios.sort_by(f64::total_cmp);
    let median = 0.5 * (ratios[(pairs - 1) / 2] + ratios[pairs / 2]);
    println!(
        "# median {median:.4}, from {:.4} to {:.4}",
        ratios[0],
        ratios[pairs - 1]
    );
}

fn series(file: &str, name: &str) {
    let o = RunOutput::read(std::path::Path::new(file)).unwrap();
    let s = o
        .series(name)
        .unwrap_or_else(|| panic!("{file}: no series {name}"));
    println!("{}", s.columns.join(","));
    for r in &s.rows {
        println!(
            "{}",
            r.iter()
                .map(|v| format!("{v:.12e}"))
                .collect::<Vec<_>>()
                .join(",")
        );
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    match a.first().map(|s| s.as_str()) {
        Some("laws") if a.len() > 1 => laws(&a[1..]),
        Some("gauge") if [5, 8, 9].contains(&a.len()) => {
            let parts = if a.len() >= 8 {
                [number(5), number(6), number(7)]
            } else {
                [1.0, 0.1, 1.0]
            };
            let sixth_order = a.get(8).is_some_and(|order| sixth(order));
            gauge(
                number(1),
                number(2) as usize,
                number(3),
                number(4),
                parts,
                sixth_order,
            )
        }
        Some("gh_order_cost") if a.len() == 3 => {
            gh_order_cost(number(1) as usize, number(2) as usize)
        }
        Some("series") if a.len() == 3 => series(&a[1], &a[2]),
        _ => panic!("see the head of solver/examples/new_checks.rs"),
    }
}
