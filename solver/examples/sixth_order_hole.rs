//! The gates of `verification/sixth-order-0.20/PLAN_BOXES.md`: prints numbers and the criteria they are held against.
//!
//!     sixth_order_hole gate0        # the right-hand sides of an exact hole at rest, fourth against sixth order
use roemer_core::spacetime::gh::{
    GhGrid, GhParams,
    data::{KerrSchild, fields},
    equations::{G, H, NF},
};
use std::f64::consts::PI;

/// The shells in which errors are measured, in units of the mass.
const SHELLS: [[f64; 2]; 2] = [[2.0, 2.5], [2.5, 3.0]];
const DISSIPATION: f64 = 0.5;

/// The hole's place between the points, in units of the spacing.
const BETWEEN: [f64; 3] = [0.3, 0.2, 0.1];

fn params() -> GhParams {
    GhParams {
        gamma0: 1.0,
        ..GhParams::default()
    }
}

/// The gain at equal computing time: E₄(h) / (E₆(h) c^(p/4)).
fn gain(fourth: f64, sixth: f64, order: f64, cost: f64) -> f64 {
    fourth / (sixth * cost.powf(0.25 * order))
}

fn order(coarse: f64, fine: f64, ratio: f64) -> f64 {
    (coarse / fine).ln() / ratio.ln()
}

/// The order of ∂_x ∂_y and ∂_x² of a sine between 32 and 64 points a wavelength.
fn orders_on_a_sine(sixth: bool) -> [f64; 2] {
    let errors = [32usize, 64].map(|n| {
        let mut g = GhGrid::new_box([n, n, 1], 1.0 / n as f64);
        g.set_sixth_order(sixth).unwrap();
        let (k, sine) = (2.0 * PI, |x: f64| (2.0 * PI * x + 0.3).sin());
        g.fill(|x| [sine(x[0]) * sine(x[1]); NF]);
        let mut squares = [0.0; 2];
        for p in 0..n * n {
            let (x, d) = (
                g.point(p / n, p % n, 0),
                g.point_derivs(p / n, p % n, 0, 10),
            );
            let cosine = |x: f64| k * (k * x + 0.3).cos();
            squares[0] += (d.d2[1][0] - cosine(x[0]) * cosine(x[1])).powi(2);
            squares[1] += (d.d2[0][0] + k * k * sine(x[0]) * sine(x[1])).powi(2);
        }
        squares.map(|s| s / (n * n) as f64)
    });
    [0, 1].map(|i| 0.5 * (errors[0][i] / errors[1][i]).log2())
}

/// The root mean square of ∂_t g_ab and ∂_t Q_ab of the exact hole in each shell. They should be zero.
fn rates(h: f64, sixth: bool) -> [f64; 2] {
    let hole = KerrSchild::schwarzschild(1.0);
    // room for the widest stencil beyond the outer shell
    let half = (3.0 / h).ceil() as usize + 6;
    let mut g = GhGrid::new_box([2 * half + 1; 3], h);
    g.origin = BETWEEN.map(|b| (b - half as f64) * h);
    g.set_sixth_order(sixth).unwrap();
    g.fill(|x| fields(&hole, 0.0, x));
    let rates = g.rhs(&params(), DISSIPATION);
    let [_, ny, nz] = g.dims();
    let (mut squares, mut count) = ([0.0; 2], [0usize; 2]);
    for p in 0..g.npts() {
        let x = g.point(p / (ny * nz), (p / nz) % ny, p % nz);
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if let Some(s) = SHELLS.iter().position(|s| r >= s[0] && r < s[1]) {
            squares[s] += rates[p * NF + G..p * NF + H]
                .iter()
                .map(|v| v * v)
                .sum::<f64>();
            count[s] += H - G;
        }
    }
    [0, 1].map(|s| (squares[s] / count[s] as f64).sqrt())
}

fn gate0() {
    for sixth in [false, true] {
        let [mixed, second] = orders_on_a_sine(sixth);
        println!(
            "sine, order {}: mixed derivative {mixed:.3}, second {second:.3}",
            if sixth { 6 } else { 4 }
        );
    }
    let spacings = [0.1, 1.0 / 15.0, 0.05];
    let all = spacings.map(|h| [false, true].map(|sixth| rates(h, sixth)));
    let mut met = true;
    for (s, shell) in SHELLS.iter().enumerate() {
        println!("shell {} to {} M", shell[0], shell[1]);
        for (h, e) in spacings.iter().zip(&all) {
            println!(
                "  h = {h:.4}: fourth {:.4e}, sixth {:.4e}",
                e[0][s], e[1][s]
            );
        }
        let of = |k: usize| {
            [0, 1].map(|i| {
                order(
                    all[i][k][s],
                    all[i + 1][k][s],
                    spacings[i] / spacings[i + 1],
                )
            })
        };
        let (four, six) = (of(0), of(1));
        println!("  orders: fourth {four:.2?}, sixth {six:.2?}");
        let g = gain(all[0][0][s], all[0][1][s], six[0], 1.29);
        println!("  gain at 0.1M at equal computing time: {g:.2}");
        met &= g >= 3.0;
    }
    println!(
        "G0 (at least 3 in both shells): {}",
        if met { "met" } else { "MISSED" }
    );
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("gate0") if a.len() == 1 => gate0(),
        _ => panic!("see the head of solver/examples/sixth_order_hole.rs"),
    }
}
