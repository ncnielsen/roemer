//! Tests of the two forms in which a step filters the evolved state ([`StateFilter`]): replaced by its low modes, as by default, or the
//! high modes removed (`roemer cce --filter remove`). Criteria: `verification/cce-rounding-0.20/PLAN.md`, R4, R6, R9 and R10.

use super::analytic::schwarzschild;
use super::complex::C64;
use super::evolve::{scri_modes, Cce, CceParams, ScriSample, StateFilter};
use super::swsh::{mode_index, Grid};
use super::tests::{rotating_about_origin, teukolsky_record};
use super::worldtube::{AdmFn, AnalyticWorldtube};

/// A static hole 2M off the worldtube's centre (R = 10M), seen from coordinates that rotate about that centre: worldtube data in every l.
fn off_centre_hole(t_end: f64) -> AnalyticWorldtube {
    let base = schwarzschild(1.0, 0.0);
    let shifted: Box<AdmFn> = Box::new(move |t, x| base(t, [x[0] - 2.0, x[1], x[2]]));
    AnalyticWorldtube { radius: 10.0, metric: rotating_about_origin(shifted, 0.05), t_range: (0.0, t_end), fd: 0.01 }
}

fn parameters(state_filter: StateFilter, t_end: f64) -> CceParams {
    CceParams { state_filter, ..CceParams::new(10, 8, 0.5, 0.0, t_end) }
}

/// Every number of a state and of the values at null infinity, as bits.
fn bits(cce: &Cce, s: &ScriSample) -> Vec<u64> {
    let complex = |f: &[C64]| f.iter().flat_map(|c| [c.re, c.im]).collect::<Vec<_>>();
    let parts = [complex(&cce.state.j), cce.state.x.concat(), cce.state.u_in.clone(), complex(&s.strain), complex(&s.news), complex(&s.psi4_integral)];
    parts.concat().iter().map(|v| v.to_bits()).collect()
}

/// By default a step gives, to the last bit, what it gives when its own filter is off and every field is then replaced by its modes up
/// to `l_filter`. Removal gives the same numbers to rounding, but not the same bits.
#[test]
fn by_default_the_state_is_replaced_by_its_low_modes_to_the_last_bit() {
    let src = off_centre_hole(10.0);
    let new = |p: CceParams| Cce::new(p, &src).unwrap();
    let mut default = new(CceParams::new(10, 8, 0.5, 0.0, 5.0));
    let mut by_hand = new(parameters(StateFilter::Off, 5.0));
    let mut removed = new(parameters(StateFilter::Remove, 5.0));
    for step in 0..6 {
        let a = default.step().unwrap();
        let b = by_hand.step().unwrap();
        let c = removed.step().unwrap();
        let (l_filter, na) = (by_hand.params.l_filter, by_hand.grid.size());
        by_hand.state.j.chunks_mut(na).for_each(|shell| by_hand.grid.filter(2, shell, l_filter));
        for i in 0..3 {
            let mut f: Vec<C64> = by_hand.state.x.iter().map(|v| C64::real(v[i])).collect();
            by_hand.grid.filter(0, &mut f, l_filter);
            by_hand.state.x.iter_mut().zip(&f).for_each(|(v, w)| v[i] = w.re);
        }
        assert!(bits(&default, &a) == bits(&by_hand, &b), "step {step}: the default is not the filter by replacement");
        assert!(bits(&default, &a) != bits(&removed, &c), "step {step}: removal changes nothing");
        let apart = default.state.x.iter().flatten().zip(removed.state.x.iter().flatten()).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
        let apart_j = default.state.j.iter().zip(&removed.state.j).map(|(p, q)| (*p - *q).abs()).fold(0.0, f64::max);
        assert!(apart < 1e-12 && apart_j < 1e-12, "step {step}: x {apart:e}, J {apart_j:e} apart");
    }
}

/// Filtering by removal 1000 times changes a field by at most twice what 125 times change it.
#[test]
fn filtering_by_removal_does_not_add_up() {
    let grid = Grid::with_n_phi(10, 22);
    for spin in [0i64, 2] {
        let mut modes = vec![C64::ZERO; grid.n_modes()];
        for (k, a) in modes.iter_mut().enumerate().take(81).skip((spin * spin) as usize) {
            *a = C64::new((1.3 * k as f64).sin(), (2.1 * k as f64).cos()) * 0.1;
        }
        let start = grid.inverse(spin, &modes);
        let change = |f: &[C64]| f.iter().zip(&start).map(|(a, b)| (*a - *b).abs()).fold(0.0, f64::max);
        let (mut f, mut early) = (start.clone(), 0.0);
        for times in 1..=1000 {
            let above = grid.part_above(spin, &f, 8);
            f.iter_mut().zip(&above).for_each(|(v, w)| *v -= *w);
            if times == 125 {
                early = change(&f);
            }
        }
        println!("spin {spin}: {early:.2e} after 125 times, {:.2e} after 1000", change(&f));
        assert!(change(&f) <= 2.0 * early, "spin {spin}: {early:e} → {:e}", change(&f));
    }
}

/// The case that ran away while the state was not filtered (`off_centre_schwarzschild_in_a_rotating_frame_stays_bounded`), filtered by
/// removal: the limits of that test, and the largest strain after u = 30 within 1 % of the default's.
#[test]
fn off_centre_schwarzschild_stays_bounded_filtered_by_removal() {
    let src = off_centre_hole(125.0);
    let strain = |state_filter: StateFilter| {
        let mut cce = Cce::new(parameters(state_filter, 120.0), &src).unwrap();
        let samples = cce.run().unwrap();
        let (g, na, l_filter) = (&cce.grid, cce.grid.size(), cce.params.l_filter);
        let high = |shell: &[C64]| {
            let a = g.forward(2, shell);
            a[mode_index(l_filter + 1, -(l_filter as i64 + 1))..].iter().map(|c| c.abs()).fold(0.0, f64::max)
        };
        let top = cce.state.j.chunks(na).map(high).fold(0.0, f64::max);
        let m = scri_modes(g, &samples, 0.5, 4, 8);
        let size = |v: &Vec<C64>| v.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt();
        let largest = |from: f64, to: f64| m.u.iter().zip(&m.strain).filter(|(u, _)| (from..to).contains(*u)).map(|(_, v)| size(v)).fold(0.0, f64::max);
        (largest(105.0, 115.0), largest(30.0, f64::INFINITY), top)
    };
    let (today, removed) = (strain(StateFilter::Replace), strain(StateFilter::Remove));
    println!("strain near u = 110, largest after u = 30, J above the filter at the end: replaced {today:?}, removed {removed:?}");
    assert!(removed.0.is_finite() && removed.0 < 20.0, "the evolution runs away: {removed:?}");
    assert!(removed.2 < 1e-14, "J has modes above l_filter: {:e}", removed.2);
    assert!((removed.1 / today.1 - 1.0).abs() <= 0.01, "the strain differs: {today:?} {removed:?}");
}

/// `roemer cce --filter remove`: the waves are those of the default to rounding, the output names the filter, and another word is refused.
#[test]
fn the_command_filters_by_removal_when_asked() {
    let dir = std::env::temp_dir().join(format!("nr_cce_filter_{}", std::process::id()));
    let input = teukolsky_record(1e-4, &dir);
    let run = |form: &[&str], out: &str| {
        let out = dir.join(out);
        let mut args = vec![input.to_str().unwrap(), "--l-max", "8", "--radial", "8", "--dt", "0.1", "--l-out", "4", "--t-end", "3"];
        args.extend(form);
        args.extend(["--out", out.to_str().unwrap()]);
        super::cli::run(&args.iter().map(|s| s.to_string()).collect::<Vec<_>>())?;
        Ok::<_, super::cli::Failed>(crate::run::output::RunOutput::read(&out).unwrap())
    };
    let (default, replaced, removed) = (run(&[], "a.h5").unwrap(), run(&["--filter", "replace"], "b.h5").unwrap(), run(&["--filter", "remove"], "c.h5").unwrap());
    assert!(removed.attr("cce").unwrap().ends_with("filter = remove"));
    assert!(!default.attr("cce").unwrap().contains("filter"));
    for name in ["strain", "news", "psi4"] {
        let rows = |o: &crate::run::output::RunOutput| o.series(name).unwrap().rows.concat();
        let (a, b, c) = (rows(&default), rows(&replaced), rows(&removed));
        assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}: 'replace' is not the default");
        let apart = a.iter().zip(&c).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        assert!(a.len() == c.len() && apart < 1e-11, "{name}: {apart:e} apart");
    }
    let refused = run(&["--filter", "none"], "d.h5").err().expect("'none' is no form of the filter");
    assert!(refused.to_string().contains("replace or remove"), "{refused}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// The time of a step with either form of the filter, in turns, at the default resolution: removal takes at most 1.05 times as long. By
/// hand, on one thread of a processor with nothing else to do: `RAYON_NUM_THREADS=1 cargo test --release -p roemer-core cost_of_a_step -- --ignored --nocapture`.
#[test]
#[ignore]
fn cost_of_a_step() {
    let src = off_centre_hole(20.0);
    let forms = [StateFilter::Replace, StateFilter::Remove];
    let mut runs = forms.map(|state_filter| Cce::new(CceParams { state_filter, ..CceParams::new(super::cli::DEFAULT_L_MAX, 12, 0.2, 0.0, 10.0) }, &src).unwrap());
    let mut shortest = [f64::INFINITY; 2];
    for _ in 0..8 {
        for (cce, t) in runs.iter_mut().zip(&mut shortest) {
            let clock = std::time::Instant::now();
            cce.step().unwrap();
            *t = t.min(clock.elapsed().as_secs_f64());
        }
    }
    println!("shortest step: replaced {:.3} s, removed {:.3} s, ratio {:.3}", shortest[0], shortest[1], shortest[1] / shortest[0]);
    assert!(shortest[1] <= 1.05 * shortest[0]);
}
