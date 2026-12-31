//! Boson stars that others have published, solved again: every printed number is met to half a unit of its last digit (the criterion of
//! `verification/blind-checks-0.15`), and half the radial step moves none by more than a quarter of a unit.
//!
//! - Macedo, Pani, Cardoso & Crispino 2013, arXiv:1307.4812, Table II: mini-boson star II, massive boson stars I and II.
//! - Palenzuela et al. 2017, arXiv:1709.06118, Table I: the ultra-compact boson stars BS1, BS2 and BS3.
//!
//! The central amplitudes are those that `solver/examples/blind_stars.rs` found to come nearest to all printed numbers at once; here they are given,
//! so a test solves each star twice and searches nothing. The factors between the solver's units and the papers' are explained there. The mini-boson
//! star's R99 is left out, as in the comparison: the paper gives two values for it.
//!
//! `cargo test --release -p roemer-core --test published_boson_stars`
use roemer_core::fields::complex_scalar::Potential;
use roemer_core::initial_data::boson_star::{BosonStar, SolveOptions};
use std::f64::consts::PI;

/// A star: its name, potential, the solver's central amplitude, and that amplitude's factor to the paper's.
struct Star {
    name: &'static str,
    potential: Potential,
    amplitude: f64,
    factor: f64,
    /// Printed central amplitude, frequency, mass, particle number and radius of 99 % of the mass, each with the unit of its last digit.
    printed: [Option<(f64, f64)>; 5],
}

const NAMES: [&str; 5] = ["central amplitude", "frequency", "mass", "particle number", "R99"];

impl Star {
    /// The differences from the printed numbers, in units of their last digits.
    fn units(&self, dr: f64) -> [f64; 5] {
        let s = BosonStar::solve(self.potential, self.amplitude, SolveOptions { dr, r_max: 400.0 }).unwrap_or_else(|e| panic!("{}: {e}", self.name));
        let ours = [self.amplitude * self.factor, s.omega, s.mass, s.number, s.r99];
        std::array::from_fn(|i| self.printed[i].map_or(0.0, |(p, unit)| (ours[i] - p) / unit))
    }

    fn meets_the_paper(&self, dr: f64) {
        let clock = std::time::Instant::now();
        let (full, half) = (self.units(dr), self.units(0.5 * dr));
        println!("{} ({:.1} s): {full:.3?} units, half the step {half:.3?}", self.name, clock.elapsed().as_secs_f64());
        for (i, name) in NAMES.iter().enumerate() {
            let off = full[i].abs().max(half[i].abs());
            assert!(off <= 0.5, "{}: the {name} is {off:.3} units of the last printed digit off", self.name);
            assert!((full[i] - half[i]).abs() <= 0.25, "{}: half the step moves the {name} by {:.3} units", self.name, half[i] - full[i]);
        }
    }
}

/// Every star on a thread of its own.
fn all_meet_the_paper(stars: &[Star], dr: f64) {
    std::thread::scope(|scope| stars.iter().for_each(|s| drop(scope.spawn(move || s.meets_the_paper(dr)))));
}

/// arXiv:1307.4812, Table II.
#[test]
fn boson_stars_of_macedo_and_others() {
    let massive = Potential::SelfInteracting { lambda: 400.0 * PI };
    let stars = [
        Star {
            name: "mini-boson star II",
            potential: Potential::Mini,
            amplitude: 0.163605678811,
            factor: (2.0 * PI).sqrt(),
            printed: [Some((0.4101, 1e-4)), Some((0.773453, 1e-6)), Some((0.53421, 1e-5)), None, None],
        },
        Star {
            name: "massive boson star I",
            potential: massive,
            amplitude: 0.026516854063,
            factor: (4.0 * PI).sqrt(),
            printed: [Some((0.094, 1e-3)), Some((0.826300, 1e-6)), Some((2.25721, 1e-5)), None, Some((15.6565, 1e-4))],
        },
        Star {
            name: "massive boson star II",
            potential: massive,
            amplitude: 0.043724843207,
            factor: (4.0 * PI).sqrt(),
            printed: [Some((0.155, 1e-3)), Some((0.795451, 1e-6)), Some((1.92839, 1e-5)), None, Some((11.3739, 1e-4))],
        },
    ];
    all_meet_the_paper(&stars, 1e-3);
}

/// arXiv:1709.06118, Table I.
#[test]
fn ultra_compact_boson_stars() {
    let star = |name, amplitude, omega, mass, number| Star {
        name,
        potential: Potential::Mini,
        amplitude,
        factor: 1.0,
        printed: [None, Some((omega, 1e-4)), Some((mass, 1e-4)), Some((number, 1e-4)), None],
    };
    let stars = [
        star("BS1", 0.495574509331, 0.8397, 0.3800, 0.3274),
        star("BS2", 0.525625136944, 0.8402, 0.3767, 0.3235),
        star("BS3", 0.560355417791, 0.8417, 0.3745, 0.3209),
    ];
    // the comparison's step, 1e-4, is the halved one here
    all_meet_the_paper(&stars, 2e-4);
}
