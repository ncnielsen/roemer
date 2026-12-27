//! The horizon of merged stars that never were punctures.

use super::*;
use crate::run::observer::Shared;

/// Two tracked stars without puncture mass (boson stars) whose merger left a black hole: the `horizon` observer
/// searches and finds it. Until 22 December 2026 it took the common-horizon branch, whose largest separation is three
/// puncture masses, zero here, and never searched (the head-on collision of boson stars). The hole is a puncture's
/// t = 0 slice (mass 1, horizon at radius ½, irreducible mass 1) in a system told that it has no puncture mass.
#[test]
fn a_horizon_is_searched_for_when_the_tracked_stars_are_no_punctures() {
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.013, 0.017, 0.011]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\nr0 = 0.5\n";
    let rf = crate::run::runfile::parse(text).unwrap();
    let mut sys = VacuumTree::new(&rf, crate::run::runner::build(&rf).unwrap(), None, "hz");
    sys.total_mass = 0.0;
    let mut shared = Shared { tracked: vec![[-0.3, 0.0, 0.0], [0.3, 0.0, 0.0]], ..Default::default() };
    let mut out = crate::run::output::RunOutput::new();
    let mut o = VacObserver { spec: rf.observe[0].clone(), st: VacState::new(&rf.observe[0]), flux: None, fields: None };
    let mut cx = ObserveCx { view: SystemView::Tree(&sys), t: 0.0, s: 0, dt: 0.1, out: &mut out, shared: &mut shared, from: 0.0, series: "horizon", index: 0 };
    let row = o.horizon(&sys, &mut cx);
    assert!((row[1] - 1.0).abs() < 0.01, "irreducible mass {} (NaN: not found or not searched)", row[1]);
}
