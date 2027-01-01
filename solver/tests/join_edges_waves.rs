//! `[evolution] join_uncopied` and `join_refill`, each alone and both together, on two waves with known solutions: the scalar wave of
//! [`scalar_wave`] through four boxes, and the quadrupole wave of [`quadrupole_wave`] out through the join of two boxes in Z4c. Part A of
//! the first experiment in `verification/buffer-points-0.20/PLAN.md`.
//!
//! `cargo test --release -p roemer-core --test join_edges_waves -- --nocapture`, and with `--ignored` the measurement (`JOIN_WAVES`: the
//! refinements of the scalar wave and the spacings of the other, such as `2,4,6;0.4,0.2`).

#[path = "common/quadrupole_wave.rs"]
mod quadrupole_wave;
#[path = "common/scalar_wave.rs"]
mod scalar_wave;

use roemer_core::mesh::join::{Edges, JoinOrder};

/// A way to join the boxes: its name and the choices.
type Way = (&'static str, Edges);

fn edges(uncopied: usize, refill: bool) -> Edges {
    let mut e = Edges::default();
    (e.uncopied, e.refill) = (uncopied, refill);
    e
}

/// (With order 4 the edge can be filled again only together with the other key.)
fn ways(join: JoinOrder) -> Vec<Way> {
    let mut all = vec![("today", Edges::default()), ("join_uncopied = 0", edges(0, false)), ("both", edges(0, true))];
    if join == JoinOrder::Six {
        all.insert(2, ("join_refill = true", edges(1, true)));
    }
    all
}

const ORDERS: [JoinOrder; 2] = [JoinOrder::Four, JoinOrder::Six];

/// Every way follows both waves, and no two ways give the same.
#[test]
fn every_way_follows_the_waves() {
    for join in ORDERS {
        let mut seen: Vec<f64> = Vec::new();
        for (name, edges) in ways(join) {
            let e = scalar_wave::at_the_join(2, join, edges, 0.5);
            println!("scalar wave, {join:?}, {name}: largest error at the join {e:.3e}");
            assert!(e > 0.0 && e < 1e-3 && !seen.contains(&e), "{join:?}, {name}: {e:e}");
            seen.push(e);
        }
        for (name, edges) in ways(join) {
            let e = quadrupole_wave::at_the_join(0.4, join, edges, &[1.0]);
            println!("quadrupole wave, {join:?}, {name}: largest error at the join {:.3e}, rms {:.3e}", e[0], e[1]);
            assert!(e[0] > 0.0 && e[0] < 0.2 && !seen.contains(&e[0]), "{join:?}, {name}: {e:?}");
            seen.push(e[0]);
        }
    }
}

fn orders(steps: &[f64], errors: &[f64]) -> Vec<String> {
    steps.windows(2).zip(errors.windows(2)).map(|(h, e)| format!("{:.2}", (e[0] / e[1]).ln() / (h[0] / h[1]).ln())).collect()
}

/// The table of part A.
#[test]
#[ignore = "a measurement of hours"]
fn measure_every_way() {
    let asked = std::env::var("JOIN_WAVES").unwrap_or("2,4,6;0.4,0.2,0.13333333333333333".into());
    let (scalar, quadrupole) = asked.split_once(';').expect("JOIN_WAVES = refinements;spacings");
    let numbers = |s: &str| s.split(',').filter(|s| !s.is_empty()).map(|s| s.parse().expect("a number")).collect::<Vec<f64>>();
    let (refinements, spacings) = (numbers(scalar), numbers(quadrupole));
    let steps: Vec<f64> = refinements.iter().map(|r| 1.0 / r).collect();
    let table = |wave: &str, steps: &[f64], error: &dyn Fn(usize, JoinOrder, &Way) -> f64| {
        for join in ORDERS {
            let mut today = f64::NAN;
            for way in ways(join) {
                let t = std::time::Instant::now();
                let e: Vec<f64> = (0..steps.len()).map(|k| error(k, join, &way)).collect();
                let Some(last) = e.last() else { continue };
                if way.0 == "today" {
                    today = *last;
                }
                let shown: Vec<String> = e.iter().map(|e| format!("{e:.3e}")).collect();
                println!("{wave} | {} | {} | {} | orders {} | {:.3} of today's | {:.0} s", join.points(), way.0, shown.join(" "), orders(steps, &e).join(" "), last / today, t.elapsed().as_secs_f64());
            }
        }
    };
    table("scalar wave", &steps, &|k, join, w| scalar_wave::at_the_join(refinements[k] as usize, join, w.1, 3.0));
    table("quadrupole wave", &spacings, &|k, join, w| quadrupole_wave::at_the_join(spacings[k], join, w.1, &[3.0, 5.0])[0]);
}
