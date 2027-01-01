//! `[evolution] join_order` on a wave with a known solution that runs out through the join of two boxes: the linear quadrupole wave regular
//! at the origin (Teukolsky 1982), with the lapse and shift at rest, for which it solves the equations. Measured with 4 and with 6 points.
//!
//! `cargo test --release -p roemer-core --test join_order_wave -- --include-ignored --nocapture`

#[path = "common/quadrupole_wave.rs"]
mod quadrupole_wave;

use quadrupole_wave::{run, Errors};
use roemer_core::mesh::join::JoinOrder;

const REGIONS: [&str; 3] = ["the finer box", "its points next to the band", "the coarser box round it"];

fn show(h: f64, join: JoinOrder, t: f64, e: &[Errors; 3]) {
    for (name, e) in REGIONS.iter().zip(e) {
        println!("spacing {h}, {join:?}, t = {t}, {name}: metric largest {:.3e} rms {:.3e}; Theta largest {:.3e} rms {:.3e}", e.metric[0], e.metric[1], e.theta[0], e.theta[1]);
    }
}

/// Both orders follow the wave through the join; the orders differ there and hardly elsewhere.
#[test]
fn the_wave_leaves_through_the_join_with_both_orders() {
    let (h, t) = (0.4, 3.0);
    let all = [JoinOrder::Four, JoinOrder::Six].map(|j| run(h, j, &[t])[0]);
    [JoinOrder::Four, JoinOrder::Six].iter().zip(&all).for_each(|(j, e)| show(h, *j, t, e));
    for e in &all {
        assert!(e.iter().all(|e| e.metric[0] < 0.2 && e.metric[0] > 0.0));
    }
    assert_ne!(all[0][1].metric, all[1][1].metric);
}

/// The numbers at two spacings and two times, and the order at which they fall.
#[test]
#[ignore = "a measurement of some minutes"]
fn measure_the_wave_at_two_spacings() {
    let times = [3.0, 5.0];
    for join in [JoinOrder::Four, JoinOrder::Six] {
        let e = [0.4, 0.2].map(|h| run(h, join, &times));
        for (k, t) in times.iter().enumerate() {
            show(0.4, join, *t, &e[0][k]);
            show(0.2, join, *t, &e[1][k]);
            for (r, name) in REGIONS.iter().enumerate() {
                let rate = |a: [f64; 2], b: [f64; 2]| [(a[0] / b[0]).log2(), (a[1] / b[1]).log2()];
                let (a, b) = (&e[0][k][r], &e[1][k][r]);
                println!("{join:?}, t = {t}, {name}: falls as h^ metric {:.2?}, Theta {:.2?} (largest, rms)", rate(a.metric, b.metric), rate(a.theta, b.theta));
            }
        }
    }
}
