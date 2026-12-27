use super::*;
use crate::run::registry::Registry;

fn of(text: &str) -> Vec<Mass> {
    crate::run::runner::initial_masses(&crate::run::runfile::parse(text).unwrap(), Registry::builtin()).unwrap()
}

const HOLES: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
points = 17
spacing = 1.0
levels = 2
[initial_data]
kind = "KIND"
SOLVER
[[initial_data.puncture]]
bare_mass = 0.5
position = [1.27, 0.23, 0.19]
momentum = [0.0, P, 0.0]
[[initial_data.puncture]]
bare_mass = 0.5
position = [-1.27, 0.23, 0.19]
momentum = [0.0, -P, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
"#;

fn holes(kind: &str, solver: &str, p: &str) -> Vec<Mass> {
    of(&HOLES.replace("KIND", kind).replace("SOLVER", solver).replace('P', p).replace("[0.0, --", "[0.0, -"))
}

/// Two holes at rest: M = m (1 + m / 2d) exactly.
#[test]
fn the_masses_of_holes_at_rest_are_exact() {
    let m = holes("punctures", "", "0.0");
    assert_eq!(m.len(), 2);
    for m in &m {
        assert_eq!(m.asked, Some((BARE, 0.5)));
        assert!((m.obtained.1 - 0.5 * (1.0 + 0.5 / (2.0 * 2.54))).abs() < 1e-14, "{m:?}");
        assert_eq!(m.deviation(), None, "a bare mass is not a mass to be judged by");
    }
}

/// The two solvers of the puncture equation and the XCTS solver give the same masses as far as this coarse grid allows, and the
/// finite-difference ones say how much their last level changed them.
#[test]
fn the_solvers_agree_on_the_masses_of_moving_holes() {
    let spectral = holes("punctures", "solver = \"spectral\"", "0.2");
    let fd = holes("punctures", "solver = \"finite_difference\"", "0.2");
    let at_rest = 0.5 * (1.0 + 0.5 / (2.0 * 2.54));
    for i in 0..2 {
        let (s, f) = (spectral[i].obtained.1, fd[i].obtained.1);
        assert!(s > at_rest + 1e-3, "{s}");
        assert!((s - f).abs() < 0.4 * (s - at_rest), "{s} {f}");
        assert!(spectral[i].error.as_ref().unwrap().contains("ADM mass"), "{:?}", spectral[i]);
        assert!(fd[i].error.as_ref().unwrap().contains("coarser level"), "{:?}", fd[i]);
    }
}

#[test]
fn a_star_is_weighed_on_the_grid() {
    let star = |levels: usize| {
        format!(
            "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\npoints = 25\nspacing = 1.6\nlevels = {levels}\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n"
        )
    };
    for levels in [1, 2] {
        let m = of(&star(levels));
        assert_eq!(m.len(), 1);
        assert!((m[0].asked.unwrap().1 - 1.506).abs() < 2e-3, "{m:?}");
        assert!(m[0].deviation().unwrap().abs() < 0.02, "{m:?}");
        assert!(m[0].line().contains("rest mass asked for 1.50"), "{}", m[0].line());
        // (off by 0.19 and 0.32 %)
        assert_eq!(m[0].warning(), None);
    }
}

const PAIR: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
points = 41
spacing = 2.0
levels = 2
[grid.chains]
first_level = 2
points = 33
[initial_data]
kind = "stars"
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[initial_data.star]]
rho_c = 1.28e-3
position = [15.0, 0.0, 0.0]
k = 100.0
[[initial_data.star]]
rho_c = 1.28e-3
position = [-15.0, 0.0, 0.0]
k = 100.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
"#;

/// Superposed stars are heavier than the stars asked for: the line says by how much, and each star has a warning.
#[test]
fn superposed_stars_show_their_excess() {
    let m = of(PAIR);
    assert_eq!(m.len(), 2);
    assert!((m[0].obtained.1 / m[1].obtained.1 - 1.0).abs() < 1e-9);
    assert!((0.05..0.25).contains(&m[0].deviation().unwrap()), "{m:?}");
    for (i, m) in m.iter().enumerate() {
        let w = m.warning().unwrap();
        let numbers = [format!("{:.6}", m.asked.unwrap().1), format!("{:.6}", m.obtained.1), format!("{:+.4} %", 100.0 * m.deviation().unwrap())];
        assert!(w.starts_with(&format!("warning: star {}: ", i + 1)) && numbers.iter().all(|n| w.contains(n)) && w.contains("added together, not solved"), "{w}");
    }
}

/// The log of a run has each warning once.
#[test]
fn a_run_warns_of_each_star_once() {
    let dir = std::env::temp_dir().join(format!("masses_warn_{}", std::process::id()));
    let mut log = Vec::new();
    let o = crate::run::runner::RunOptions::default().stop_after_steps(Some(1));
    crate::run::runner::run_with(&crate::run::runfile::parse(PAIR).unwrap(), "pair", &dir, &[], &o, |l| log.push(l.to_string())).unwrap();
    std::fs::remove_dir_all(&dir).ok();
    for star in ["pair: warning: star 1: rest mass", "pair: warning: star 2: rest mass"] {
        assert_eq!(log.iter().filter(|l| l.starts_with(star)).count(), 1, "{log:#?}");
    }
}

/// A star warns beyond the limit, to either side, and not at it; a hole never does, nor a star that is asked for no mass.
#[test]
fn the_limit_of_the_warning() {
    let star = |asked: f64, obtained: f64| Mass { body: "star 1".into(), asked: Some((REST, asked)), obtained: (REST, obtained), solver: "TOV solution put on the grid".into(), error: None };
    for (asked, obtained) in [(1.0, 1.01), (1.0, 0.99), (1.5, 1.515), (1.4, 1.386), (1.5, 1.506), (1.5, 1.494)] {
        assert_eq!(star(asked, obtained).warning(), None);
    }
    for (asked, obtained) in [(1.0, 1.0101), (1.0, 0.9899)] {
        let w = star(asked, obtained).warning().unwrap();
        assert!(w.contains("1.0100 %") && w.ends_with("more than 1 %"), "no reason is known: {w}");
    }
    assert_eq!(Mass { asked: Some((BARE, 1.0)), obtained: (OWN_END, 2.0), ..star(1.0, 1.0) }.warning(), None);
    assert_eq!(Mass { asked: Some((CHRISTODOULOU, 1.0)), obtained: (CHRISTODOULOU, 2.0), ..star(1.0, 1.0) }.warning(), None);
    assert_eq!(Mass { asked: None, ..star(1.0, 1.0) }.warning(), None);
}

#[test]
fn a_boson_star_has_no_mass_to_be_compared() {
    let m = of("format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\npoints = 17\nspacing = 4.0\nlevels = 1\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n");
    assert!(m[0].asked.is_none() && m[0].obtained.1 > 0.3 && m[0].line().contains("no mass asked for"), "{m:?}");
}
