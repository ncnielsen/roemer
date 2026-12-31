//! Tests of the reader of run files.

use super::*;
use crate::run::checkpoint::identity::Identity;

const HOLES: &str = r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.5
points = 49
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 0.5
position = [0.0, 0.0, 1.0]
[[initial_data.puncture]]
bare_mass = 0.5
position = [0.0, 0.0, -1.0]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 60.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "horizon"
body = "common"
every = 1.0
level = 3
r0 = 1.0
[[observe]]
kind = "psi4"
every = 1.0
radius = 9.0
"#;

const STAR: &str = r#"format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 41
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
"#;

/// `text` with `lines` first in its table `[at]`, which is added when it has none.
fn with(text: &str, at: &str, lines: &str) -> String {
    let head = format!("[{at}]\n");
    if text.contains(&head) { text.replacen(&head, &format!("{head}{lines}\n"), 1) } else { format!("{text}{head}{lines}\n") }
}

/// `text` with `line` in the place of the line of the same key in the table `[at]`.
fn changed(text: &str, at: &str, line: &str) -> String {
    let key = line.split(' ').next().unwrap();
    let (before, after) = text.split_once(&format!("[{at}]\n")).unwrap();
    let old = after.lines().find(|l| l.split(' ').next() == Some(key)).unwrap_or_else(|| panic!("no {key} in [{at}]"));
    format!("{before}[{at}]\n{}", after.replacen(old, line, 1))
}

fn ok(text: &str) -> RunFile {
    parse(text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

#[track_caller]
fn refused(text: &str, why: &str) {
    let e = parse(text).map(|_| ()).expect_err(why).to_string();
    assert!(e.contains(why), "expected: {why}\ngot: {e}");
}

/// Only the setting `key` differs between two files of one kind: a run of the one does not go on from a checkpoint of the other, and may
/// branch from it.
fn numerics_differ(a: &RunFile, b: &RunFile, key: &str) {
    for (a, b) in [(a, b), (b, a)] {
        let e = a.identity.may_resume(&b.identity, "a.ckpt").unwrap_err();
        assert!(e.contains(key) && e.contains(" was ") && !e.contains("; "), "{key}: {e}");
        a.identity.may_branch(&b.identity).unwrap();
    }
}

#[test]
fn a_binary_is_read() {
    let r = ok(HOLES);
    assert_eq!(r.grid.levels, 3);
    assert!(!r.grid.periodic);
    match &r.initial_data {
        InitialDataSpec::Punctures(p, solver) => {
            assert_eq!(*solver, PunctureSolver::FiniteDifference);
            assert_eq!(p.len(), 2);
            assert_eq!(p[1].position, [0.0, 0.0, -1.0]);
            assert_eq!(p[0].momentum, [0.0; 3]);
        }
        other => panic!("{other:?}"),
    }
    assert!(r.gauge.pre_collapsed_lapse && r.gauge.params == crate::spacetime::z4c::Z4cParams::default());
    assert_eq!(r.evolution.courant, 0.25);
    assert_eq!(r.observe.len(), 2);
    assert_eq!((r.observe[1].every, r.observe[1].name.as_str()), (1.0, "psi4"));
    assert_eq!(r.observe[0].keys.get("level").and_then(|v| v.as_integer()), Some(3));
    assert!(is_run_file(HOLES));
}

/// The first lines: the format, the version of the defaults and the system are required; older formats name the program that reads them.
#[test]
fn the_first_lines_are_checked() {
    for v in [2, 3] {
        refused(&HOLES.replace("format = 4", &format!("format = {v}")), "read by roemer 0.16");
    }
    refused(&HOLES.replace("format = 4", "format = 5"), "format = 5: this program reads run files of format 4");
    refused(&HOLES.replace("format = 4\n", ""), "format = 4 is missing");
    refused(&HOLES.replace("defaults = \"0.16\"\n", ""), "defaults is required");
    refused(&HOLES.replace("system = \"vacuum\"\n", ""), "system is required");
    refused(&HOLES.replace("\"0.16\"", "\"0.15\""), "the oldest defaults of this format are those of 0.16");
    refused(&HOLES.replace("\"0.16\"", "\"9.0\""), "this program knows the defaults up to");
    refused(&HOLES.replace("\"0.16\"", "\"new\""), "use a version of the program");
    refused(&HOLES.replace("\"vacuum\"", "\"fluid\""), "kind = \"punctures\" belongs to system = \"vacuum\"");
}

/// One refusal names everything that is wrong with the keys and values.
#[test]
fn a_file_with_three_mistakes_names_all_three() {
    let text = changed(&with(&changed(HOLES, "grid", "spacing = -0.5"), "evolution", "disipation = 0.1"), "initial_data.puncture]", "bare_mass = -0.5");
    let e = parse(&text).unwrap_err().to_string();
    for part in ["[grid] spacing = -0.5", "[evolution] unknown key 'disipation'", "dissipation", "[[initial_data.puncture 1]] bare_mass = -0.5"] {
        assert!(e.contains(part), "{part}: {e}");
    }
}

/// Values that make no sense: t_end ≤ 0, every ≤ 0, dissipation outside [0, 1]; the limits themselves are accepted.
#[test]
fn nonsense_values_are_refused() {
    refused(&changed(HOLES, "evolution", "t_end = -5.0"), "t_end = -5");
    refused(&changed(HOLES, "evolution", "t_end = 0.0"), "t_end = 0");
    refused(&HOLES.replacen("every = 1.0", "every = -1.0", 1), "every = -1.0: use a number > 0");
    for d in ["50.0", "-0.1"] {
        refused(&with(HOLES, "evolution", &format!("dissipation = {d}")), &format!("dissipation = {d}: use a number from 0 to 1"));
    }
    for d in ["0.0", "1.0", "0.5"] {
        ok(&with(HOLES, "evolution", &format!("dissipation = {d}")));
    }
    refused(&HOLES.replace("\"horizon\"", "\"hrizon\""), "[[observe 1]] kind");
    refused(&with(HOLES, "gauge", "lapse = \"maximal\""), "[gauge] lapse");
    refused(&with(HOLES, "initial_data", "solver = \"multigrid\""), "[initial_data] solver");
    refused(&with(HOLES, "initial_data", "solver = \"spectral\"\nn_b = 2"), "n_b = 2");
}

/// `[device]` says where a run is computed and `[checkpoint]` what is kept: read, checked, and no part of the identity.
#[test]
fn device_and_checkpoint_are_not_part_of_the_identity() {
    let on = |keys: &str| with(HOLES, "device", keys);
    let plain = ok(HOLES);
    let r = ok(&on("kind = \"gpu\"\nram_expansion = true\nmemory_budget_gb = 1.5"));
    assert_eq!(r.device.memory, crate::run::residency::GpuMemory { ram_expansion: true, budget: Some(1_500_000_000) });
    assert_eq!(ok(&on("kind = \"gpu\"\nram_expansion = false")).device.memory, Default::default());
    refused(&on("kind = \"gpu\"\nram_expansion = \"auto\""), "ram_expansion must be true or false");
    refused(&on("ram_expansion = true"), "ram_expansion");
    refused(&on("kind = \"gpu\"\nmemory_budget_gb = 2"), "memory_budget_gb");
    refused(&on("kind = \"gpu\"\nram_expansion = true\nmemory_budget_gb = 0"), "use a number > 0");
    let two = ok(&on("kind = \"gpu\"\ngpus = 2\nblock_points = 16"));
    assert!(plain.device.cards.first_card_only() && !two.device.cards.first_card_only());

    let kept = ok(&with(HOLES, "checkpoint", "keep_last = true\nminutes = 5"));
    assert!(kept.evolution.keep_last_checkpoint && !plain.evolution.keep_last_checkpoint);
    refused(&with(HOLES, "checkpoint", "keep_last = 1"), "keep_last must be true or false");
    refused(&with(HOLES, "checkpoint", "keep = true"), "unknown key 'keep'");
    refused(&HOLES.replacen("[grid]", "checkpoint = true\n[grid]", 1), "[checkpoint] must be a table");
    for r in [&r, &two, &kept] {
        assert_eq!(r.identity, plain.identity);
    }
}

/// The numerical choices of `[evolution]`: their defaults, their other values, and that each is part of the identity.
#[test]
fn choices_of_the_evolution_are_read() {
    use crate::mesh::join::JoinOrder;
    use crate::spacetime::z4c::RicciGamma;
    use crate::spacetime::z4c_grid::OuterEdge;
    let base = ok(HOLES);
    assert_eq!(base.gauge.params.ko_shift_weight, 0.0);
    assert!(!base.gauge.params.damping.divide_by_lapse);
    assert_eq!((base.evolution.outer_edge, base.evolution.join_order, base.gauge.params.ricci_gamma), (OuterEdge::InteriorRate, JoinOrder::Four, RicciGamma::Evolved));
    let on = |at: &str, line: &str| ok(&with(HOLES, at, line));

    let r = on("evolution", "dissipation_shift_weight = 1.5");
    assert_eq!(r.gauge.params.ko_shift_weight, 1.5);
    numerics_differ(&r, &base, "[evolution] dissipation_shift_weight");
    let r = on("evolution.damping", "divide_by_lapse = true");
    assert!(r.gauge.params.damping.divide_by_lapse && r.gauge.params.damping.kappa1 == 0.02);
    numerics_differ(&r, &base, "[evolution.damping] divide_by_lapse");
    let ccz4 = with(HOLES, "evolution", "formulation = \"ccz4\"");
    let half = ok(&with(&ccz4, "evolution.damping", "kappa3 = 0.5"));
    assert_eq!((half.gauge.params.damping.kappa3, ok(&ccz4).gauge.params.damping.kappa3), (0.5, 1.0));
    numerics_differ(&half, &ok(&ccz4), "[evolution.damping] kappa3");
    assert_eq!(ok(&with(&ccz4, "evolution.damping", "kappa3 = 1.0")).identity, ok(&ccz4).identity);
    refused(&with(HOLES, "evolution.damping", "kappa3 = 0.5"), "ccz4");
    refused(&with(&ccz4, "evolution.damping", "kappa3 = 1.5"), "kappa3");
    let r = on("boundary", "kind = \"sommerfeld\"");
    assert_eq!((r.evolution.outer_edge, r.evolution.outer_edge.radpower()), (OuterEdge::Sommerfeld, None));
    numerics_differ(&r, &base, "[boundary] kind");
    assert_eq!((base.evolution.radpower(), r.evolution.radpower()), (Some(1.0), None));
    let r = on("boundary", "fall_off = 3");
    assert_eq!((r.evolution.outer_edge, r.evolution.radpower()), (OuterEdge::InteriorRate, Some(3.0)));
    numerics_differ(&r, &base, "[boundary] fall_off");
    let r = on("evolution", "join_order = 6");
    assert_eq!(r.evolution.join_order, JoinOrder::Six);
    numerics_differ(&r, &base, "[evolution] join_order");
    let r = on("evolution", "ricci_gamma = \"from_metric\"");
    assert_eq!(r.gauge.params.ricci_gamma, RicciGamma::FromMetric);
    numerics_differ(&r, &base, "[evolution] ricci_gamma");
    // a default written out is the file without it
    for (at, line) in [("evolution", "dissipation_shift_weight = 0.0"), ("evolution", "dissipation_shift_weight = 0"), ("evolution.damping", "divide_by_lapse = false"), ("boundary", "kind = \"interior_rate\""), ("boundary", "fall_off = 1.0"), ("boundary", "fall_off = 1"), ("evolution", "join_order = 4"), ("evolution", "ricci_gamma = \"evolved\"")] {
        assert_eq!(on(at, line).identity, base.identity, "{line}");
    }
    for (at, line, why) in [
        ("evolution", "dissipation_shift_weight = -1.0", "use a number from 0 to 10"),
        ("evolution", "dissipation_shift_weight = \"8/3\"", "dissipation_shift_weight must be a number"),
        ("evolution.damping", "divide_by_lapse = 1", "divide_by_lapse must be true or false"),
        ("boundary", "kind = \"radiative\"", "[boundary] kind"),
        ("boundary", "kind = 1.0", "[boundary] kind"),
        ("boundary", "fall_off = -1.0", "use a number from 0 to 10"),
        ("boundary", "kind = \"sommerfeld\"\nfall_off = 3.0", "[boundary] fall_off"),
        ("evolution", "join_order = 5", "[evolution] join_order"),
        ("evolution", "join_order = 6.0", "[evolution] join_order"),
        ("evolution", "ricci_gamma = \"metric\"", "\"evolved\" or \"from_metric\""),
        ("evolution", "ricci_gamma = true", "[evolution] ricci_gamma"),
    ] {
        refused(&with(HOLES, at, line), why);
    }
    refused(&with(&changed(HOLES, "evolution.damping", "kappa1 = 0.0"), "evolution.damping", "divide_by_lapse = true"), "divide_by_lapse has no effect with kappa1 = 0");
    let bssn = with(&HOLES.replace("[evolution.damping]\nkappa1 = 0.02\n", ""), "evolution", "formulation = \"bssn\"");
    ok(&bssn);
    refused(&with(&bssn, "evolution.damping", "divide_by_lapse = true"), "BSSN");
    for f in ["bssn", "ccz4", "z4cc"] {
        let text = if f == "bssn" { bssn.clone() } else { with(HOLES, "evolution", &format!("formulation = \"{f}\"")) };
        refused(&with(&text, "evolution", "ricci_gamma = \"from_metric\""), "ricci_gamma");
    }
}

/// The solver of a file that names none: spectral for one or two punctures with a momentum or a spin, finite differences for three or
/// more; holes at rest need no solve. Either can be named.
#[test]
fn the_puncture_solver_follows_the_data() {
    let spectral = PunctureSolver::Spectral(crate::initial_data::two_punctures::SpectralResolution::default());
    let of = |t: &str| match ok(t).initial_data {
        InitialDataSpec::Punctures(_, s) => s,
        other => panic!("{other:?}"),
    };
    let moving = HOLES.replacen("bare_mass = 0.5", "bare_mass = 0.5\nmomentum = [0.0, 0.1, 0.0]", 1);
    let spinning = HOLES.replacen("bare_mass = 0.5", "bare_mass = 0.5\nspin = [0.0, 0.0, 0.1]", 1);
    let third = |t: &str| t.replacen("[gauge]", "[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [3.0, 0.03, 0.03]\n[gauge]", 1);
    let named = |t: &str, s: &str| with(t, "initial_data", &format!("solver = \"{s}\""));
    assert_eq!(of(HOLES), PunctureSolver::FiniteDifference);
    assert_eq!(of(&moving), spectral);
    assert_eq!(of(&spinning), spectral);
    assert_eq!(of(&third(&moving)), PunctureSolver::FiniteDifference);
    assert_eq!(of(&named(&moving, "finite_difference")), PunctureSolver::FiniteDifference);
    assert_eq!(of(&named(HOLES, "spectral")), spectral);
    let r = of(&with(HOLES, "initial_data", "solver = \"spectral\"\nn_a = 30\nn_phi = 12"));
    assert!(matches!(r, PunctureSolver::Spectral(r) if (r.n_a, r.n_b, r.n_phi) == (30, 40, 12)), "{r:?}");
}

/// `[fluid] excision_lapse`: the default 0.3, in [0, 1), for fluids only.
#[test]
fn fluid_excision_lapse() {
    assert_eq!(ok(&with(STAR, "fluid", "excision_lapse = 0.1")).evolution.fluid_excision_lapse, Some(0.1));
    refused(&with(STAR, "fluid", "excision_lapse = 1.0"), "excision_lapse = 1.0");
    refused(&with(HOLES, "fluid", "excision_lapse = 0.2"), "[fluid] belongs to system = \"fluid\"");
}

/// `[fluid.eos]` of stars: the Γ law of a polytrope, named and written-out pieces; what belongs to another kind is refused.
#[test]
fn star_equation_of_state() {
    use crate::hydro::eos::{Eos, GammaLaw};
    let bare = STAR.replace("k = 100.0\n", "").replace("kind = \"gamma_law\"\ngamma = 2.0\n", "");
    let eos = |keys: &str| with(&bare, "fluid.eos", keys);
    assert_eq!(ok(STAR).initial_data.fluid_eos(), Some(Eos::GammaLaw(GammaLaw { gamma: 2.0 })));
    let sly = ok(&eos("kind = \"piecewise\"\nname = \"sly\"\ngamma_th = 1.8"));
    assert!(matches!(&sly.initial_data, InitialDataSpec::Tov { eos: Some(e), .. } if e.name == "sly" && e.gamma_th == 1.8), "{:?}", sly.initial_data);
    let d = crate::run::runner::describe(&sly);
    assert!(d.contains("equation of state: piecewise polytrope with 7 piece(s)") && d.contains("Gamma_th = 1.8"), "{d}");
    let pieces = ok(&eos("kind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0, 2.5]\ndensities = [1e-3]"));
    match pieces.initial_data.fluid_eos() {
        Some(Eos::Hybrid(h)) => assert_eq!((h.cold.n, h.gamma_th, h.cold.k[0]), (2, 1.75, 100.0)),
        other => panic!("{other:?}"),
    }
    for (keys, why) in [
        ("kind = \"piecewise\"\nname = \"nonesuch\"", "nonesuch"),
        ("kind = \"gamma_law\"\ngamma = 2.0\ngamma_th = 1.75", "gamma_th"),
        ("kind = \"piecewise\"\nname = \"sly\"\ngamma_th = 0.9", "gamma_th = 0.9"),
        ("k0 = 100.0\ngammas = [2.0]", "kind is required"),
        ("kind = \"tabular\"", "kind = \"tabular\""),
        ("kind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0]\ntable = \"x.h5\"", "table"),
        ("kind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0, 2.5]\ndensities = []", "one dividing density fewer"),
        ("kind = \"from_data\"", "from_data"),
    ] {
        refused(&eos(keys), why);
    }
    refused(&with(&eos("kind = \"piecewise\"\nname = \"sly\""), "initial_data", "k = 100.0"), "[initial_data] k");
    let stars = eos("kind = \"piecewise\"\nname = \"apr4\"").replace("points = 41", "points = 41\nlevels = 2").replace("kind = \"tov\"\nrho_c = 1.28e-3\n", "kind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.4e-3\nposition = [0.0, 0.0, 0.0]\n");
    assert!(matches!(ok(&stars).initial_data.fluid_eos(), Some(Eos::Hybrid(_))));
    refused(&stars.replace("rho_c = 1.4e-3", "rho_c = 1.4e-3\nk = 100.0"), "[[initial_data.star 1]] k");
    let xcts = STAR.replace("kind = \"tov\"\n", "kind = \"xcts\"\n[[initial_data.star]]\n");
    assert!(matches!(ok(&xcts).initial_data.fluid_eos(), Some(Eos::GammaLaw(_))));
}

/// Data of LORENE: their keys, defaults and refusals.
#[test]
fn lorene_initial_data() {
    let base = STAR.replace("spacing = 0.5\npoints = 41", "spacing = 1.0\npoints = 61").replace("kind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n", "kind = \"lorene\"\nfile = \"b\"\n").replace("kind = \"gamma_law\"\ngamma = 2.0", "kind = \"from_data\"");
    let rf = ok(&base);
    assert_eq!(rf.initial_data, InitialDataSpec::Lorene(LoreneSpec { file: "b".into(), rho_atm: 1e-10, gauge_from_data: true, star_centres: Vec::new(), fuka: None }));
    assert!(rf.initial_data.is_star());
    assert_eq!(rf.inputs, [Input { key: "[initial_data] file".into(), path: "b".into() }]);
    let rf = ok(&with(&changed(&base, "fluid.atmosphere", "rho_atm = 1e-9"), "gauge", "initial = \"one\""));
    assert!(matches!(rf.initial_data, InitialDataSpec::Lorene(LoreneSpec { rho_atm: 1e-9, gauge_from_data: false, .. })));
    refused(&base.replace("file = \"b\"\n", ""), "file is required");
    refused(&with(&base, "gauge", "initial = \"xcts\""), "[gauge] initial");
    refused(&with(&base, "initial_data", "k = 100.0"), "unknown key 'k'");
    // the stars' centres: two, each a position; they are the stars' positions for the layout
    let centre = |x: &str| format!("[[initial_data.star_centre]]\nposition = {x}\n");
    let two = format!("{base}{}{}", centre("[-15.0, 0.0, 0.0]"), centre("[15.0, 0.5, 0.0]"));
    let rf = ok(&two);
    assert_eq!(rf.initial_data.star_positions(), vec![[-15.0, 0.0, 0.0], [15.0, 0.5, 0.0]]);
    assert_eq!(rf.initial_data.follow_positions().len(), 2);
    refused(&format!("{base}{}", centre("[-15.0, 0.0, 0.0]")), "two stars");
    refused(&two.replacen("position", "centre", 1), "unknown key 'centre'");
}

/// The Gamma driver's damping η times the coarsest step must stay at or below 2 (explicit Runge–Kutta on the stiff
/// term −η β^i): η = 2 with Δt = 6 is refused, η = 0.3 accepted, and a frozen or harmonic shift is not checked.
#[test]
fn gamma_driver_damping_must_be_stable_on_the_coarsest_level() {
    let base = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 24.0\npoints = 21\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    let e = parse(base).unwrap_err();
    assert!(e.contains("η·Δt = 12.00") && e.contains("eta ≤ 0.333"), "{e}");
    ok(&base.replace("eta = 2.0", "eta = 0.3"));
    ok(&base.replace("eta = 2.0", "shift = \"frozen\""));
    ok(&base.replace("spacing = 24.0", "spacing = 4.0"));
}

/// `[fluid] reconstruction`, `riemann`, `positivity`.
#[test]
fn fluid_scheme_keys() {
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let on = |keys: &str| with(STAR, "fluid", keys);
    assert!(ok(STAR).evolution.fluid_scheme.is_default());
    let r = ok(&on("reconstruction = \"wenoz\"\nriemann = \"hllc\"\npositivity = true"));
    assert_eq!(r.evolution.fluid_scheme, FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true });
    for (k, rec) in [("mc", Reconstruction::Mc), ("ppm", Reconstruction::Ppm), ("mp5", Reconstruction::Mp5)] {
        assert_eq!(ok(&on(&format!("reconstruction = \"{k}\""))).evolution.fluid_scheme.reconstruction, rec);
    }
    assert_eq!(ok(&on("reconstruction = \"mc\"\nriemann = \"hlle\"\npositivity = false")).identity, ok(STAR).identity);
    refused(&on("reconstruction = \"weno7\""), "[fluid] reconstruction");
    refused(&on("riemann = \"roe\""), "[fluid] riemann");
    refused(&on("positivity = 1"), "[fluid] positivity");
}

/// `[fluid.magnetic]`: its keys and their defaults; wrong values, HLLC and runs without a fluid are refused.
#[test]
fn the_magnetic_field() {
    let star = STAR.replace("spacing = 0.5\npoints = 41", "spacing = 1.0\npoints = 25");
    let on = |keys: &str| with(&star, "fluid.magnetic", keys);
    assert!(ok(&star).evolution.mhd.is_none());
    let m = ok(&on("b_max = 1e-4\nn_s = 1\np_cut = 0.4\nxi = 3.0")).evolution.mhd.unwrap();
    assert_eq!((m.field.b_max, m.field.a_b, m.field.n_s, m.field.p_cut, m.xi), (Some(1e-4), None, 1.0, 0.4, Some(3.0)));
    let d = ok(&on("")).evolution.mhd.unwrap();
    assert_eq!((d.field.a_b, d.field.b_max, d.field.n_s, d.field.p_cut, d.xi), (None, None, 2.0, 0.04, None));
    for (bad, why) in [
        ("a_b = 1.0\nb_max = 1.0", "one of a_b, b_max and e_mag"),
        ("e_mag = 1e-5\nb_max = 1.0", "one of a_b, b_max and e_mag"),
        ("e_mag = -1.0", "e_mag"),
        ("w_max = 0.5", "w_max"),
        ("p_limits = 1", "true or false"),
        ("a_outer = \"copy\"", "a_outer"),
        ("b_max = 1.0\np_cut = 1.5", "p_cut"),
        ("b_max = 1.0\nn_s = 0.5", "n_s"),
        ("xi = -1.0", "xi"),
        ("beta = 1.0", "unknown key"),
    ] {
        refused(&on(bad), why);
    }
    refused(&with(&on(""), "fluid", "riemann = \"hllc\""), "HLLE");
    refused(&with(HOLES, "fluid.magnetic", ""), "belongs to system = \"fluid\"");
}

/// `[fluid] prolongation`: `"mc"` when not given, on refined grids.
#[test]
fn prolongation_key() {
    use crate::hydro::fluid_cells::Prolongation;
    let refined = with(STAR, "grid", "levels = 2");
    let on = |v: &str| with(&refined, "fluid", &format!("prolongation = \"{v}\""));
    let (unnamed, minmod, mc) = (ok(&refined), ok(&on("minmod")), ok(&on("mc")));
    assert_eq!((unnamed.evolution.prolongation, minmod.evolution.prolongation), (Prolongation::Mc, Prolongation::Minmod));
    assert_eq!(mc.evolution.fluid_options(crate::hydro::eos::GammaLaw::new(2.0), 1e-10).prolongation, Prolongation::Mc);
    assert_eq!(unnamed.identity, mc.identity);
    numerics_differ(&minmod, &unnamed, "[fluid] prolongation");
    refused(&on("weno"), "\"mc\" or \"minmod\"");
}

/// `[fluid] coupling`: off without the key, which then stands nowhere in the run's settings; refused where the cells are the points.
#[test]
fn coupling_key() {
    use crate::hydro::fluid_cells::Coupling;
    let refined = with(STAR, "grid", "levels = 2");
    let on = |v: &str| with(&refined, "fluid", &format!("coupling = \"{v}\""));
    let (unnamed, fourth) = (ok(&refined), ok(&on("fourth_order")));
    assert_eq!((unnamed.evolution.coupling, fourth.evolution.coupling), (Coupling::Mean, Coupling::FourthOrder));
    assert_eq!(fourth.evolution.fluid_options(crate::hydro::eos::GammaLaw::new(2.0), 1e-10).coupling, Coupling::FourthOrder);
    let named = |r: &RunFile| r.identity.settings.iter().any(|(key, _)| key.contains("coupling"));
    assert!(!named(&unnamed) && named(&fourth));
    numerics_differ(&fourth, &unnamed, "[fluid] coupling");
    refused(&on("mean"), "\"fourth_order\"");
    refused(&on("sixth_order"), "\"fourth_order\"");
    refused(&with(STAR, "fluid", "coupling = \"fourth_order\""), "star on one level");
}

/// `[fluid.atmosphere]`: its values, its defaults, and what is refused.
#[test]
fn atmosphere_keys() {
    use crate::hydro::fluid3d::{Atmosphere, FailedRecovery};
    let on = |keys: &str| with(STAR, "fluid.atmosphere", keys);
    let keep = Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..Atmosphere::default() };
    assert_eq!(ok(STAR).evolution.atmosphere, keep);
    assert_eq!(ok(&on("threshold = 100\npressure_floor = 1e-16")).identity, ok(STAR).identity);
    let all = "threshold = 1\nreset_below = 1e-6\ncold_below = 1e-4\nprofile = { r0 = 60.0, power = 3 }\npressure_floor = 1e-22";
    let r = ok(&on(all));
    let want = Atmosphere { threshold: 1.0, reset_below: Some(1e-6), cold_below: Some(1e-4), profile: Some((60.0, 3.0)), pressure_floor: Some(1e-22), rho_floor: None, temperature_power: None, ..keep };
    assert_eq!(r.evolution.atmosphere, want);
    let old = ok(&on(&format!("{all}\nfailed_recovery = \"atmosphere\"")));
    assert_eq!(old.evolution.atmosphere, Atmosphere { failed_recovery: FailedRecovery::Atmosphere, ..want });
    numerics_differ(&old, &r, "[fluid.atmosphere] failed_recovery");
    // the profile as a table of its own
    let apart = ok(&with(&on(&all.replace("profile = { r0 = 60.0, power = 3 }\n", "")), "fluid.atmosphere.profile", "r0 = 60.0\npower = 3"));
    assert_eq!((apart.evolution, apart.identity), (r.evolution, r.identity));
    // with the magnetic field a failed recovery is reset to the atmosphere
    let mhd = with(STAR, "fluid.magnetic", "");
    assert_eq!(ok(&mhd).evolution.atmosphere.failed_recovery, FailedRecovery::Atmosphere);
    refused(&with(&mhd, "fluid.atmosphere", "failed_recovery = \"keep_density\""), "failed_recovery");
    ok(&with(&mhd, "fluid.atmosphere", "failed_recovery = \"atmosphere\""));
    for (bad, why) in [
        ("threshold = 0.5", "threshold = 0.5"),
        ("reset_below = 0", "reset_below = 0"),
        ("reset_below = 1e-4\ncold_below = 1e-6", "is above cold_below"),
        ("profile = { r0 = 60.0 }", "power is required"),
        ("profile = { r0 = -1.0, power = 3 }", "r0 = -1.0: use a number > 0"),
        ("profile = { r0 = 1.0, power = 3, centre = 0 }", "unknown key 'centre'"),
        ("pressure_floor = -1e-20", "pressure_floor"),
        ("floor = 1e-20", "[fluid.atmosphere] unknown key 'floor'"),
        ("failed_recovery = \"cold\"", "failed_recovery = \"cold\": use \"keep_density\" or \"atmosphere\""),
        ("failed_recovery = 1", "failed_recovery must be"),
    ] {
        refused(&on(bad), why);
    }
}

/// The keys of `[[observe]]` and their types; two observers of one kind need names, and no name twice.
#[test]
fn observer_keys_are_checked() {
    let obs = |keys: &str| format!("{HOLES}[[observe]]\nevery = 1.0\n{keys}\n");
    ok(&obs("kind = \"waves\"\nradii = [6, 8.5]\nl_max = 4\nn_theta = 12"));
    let named = HOLES.replace("kind = \"horizon\"", "kind = \"horizon\"\nname = \"common\"");
    let second = |name: &str| format!("{named}[[observe]]\nkind = \"horizon\"\nevery = 0.5\nr0 = 1\nbody = 2\nlevel = 3{name}\n");
    let r = ok(&second("\nname = \"of_the_second\""));
    assert_eq!((r.observe[0].name.as_str(), r.observe[2].name.as_str(), r.observe[2].body()), ("common", "of_the_second", Some(2)));
    refused(&second(""), "[[observe 3]] horizon: name is required");
    refused(&second("\nname = \"common\""), "the name \"common\" is that of [[observe 1]] too");
    refused(&second("\nname = \"a/b\""), "name = \"a/b\": use letters");
    let e = parse(&obs("kind = \"adm\"\nradius = \"far\"")).unwrap_err().to_string();
    assert!(e.contains("[[observe 3]] adm: radius must be a number"), "{e}");
    for (bad, why) in [
        ("kind = \"constraints\"\nlevel = 1.5", "level must be a whole number"),
        ("kind = \"constraints\"\nlevel = -1", "level"),
        ("kind = \"track\"\nlevel = 1", "track: unknown key 'level'"),
        ("kind = \"waves\"\nradii = 10.0", "radii must be a list of numbers"),
        ("kind = \"waves\"\nradii = [10.0, \"x\"]", "radii must be a list of numbers"),
        ("kind = \"track\"\ncentre = [0, 0]", "unknown key 'centre'"),
        ("kind = \"fields\"\nfields = \"alpha\"", "fields must be a list of strings"),
        ("kind = \"fields\"\nlevels = \"some\"", "levels must be \"all\" or a list of whole numbers"),
        ("kind = \"adm\"\nr = 10.0", "adm: unknown key 'r'"),
    ] {
        refused(&obs(bad), why);
    }
    refused(&HOLES.replacen("every = 1.0\n", "", 1), "[[observe 1]] horizon: every is required");
}

/// An extension's kind is checked against its entry and kept unparsed for the extension to build.
#[test]
fn an_extensions_kind_is_passed_through() {
    let t = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"test:my_extension\"\namplitude = 0.04\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    refused(t, "kind = \"test:my_extension\"");
    match parse_with(t, &crate::run::registry::for_tests()).unwrap().initial_data {
        InitialDataSpec::Other { kind, table } => {
            assert_eq!(kind, "test:my_extension");
            assert_eq!(table.get("amplitude").and_then(|v| v.as_float()), Some(0.04));
        }
        other => panic!("{other:?}"),
    }
}

/// The paths in a run file count from its folder; an input file is part of the identity by its place in the file, not by its path.
#[test]
fn paths_count_from_the_files_folder() {
    let text = STAR.replace("k = 100.0\n", "").replace("kind = \"gamma_law\"\ngamma = 2.0", "kind = \"from_data\"").replace("kind = \"tov\"\nrho_c = 1.28e-3\n", "kind = \"lorene\"\nfile = \"../data/b.values\"\n");
    let read = |text: &str, folder: &str| parse_in(text, Path::new(folder), Registry::builtin()).unwrap();
    let r = read(&text, "study/runs");
    assert_eq!(r.inputs[0].path, "study/runs/../data/b.values");
    let absolute = read(&text.replace("../data", "/data"), "study/runs");
    assert_eq!(absolute.inputs[0].path, "/data/b.values");
    assert_eq!(r.identity, absolute.identity);
    let said = notes(&text, Path::new("study/runs"), Registry::builtin());
    assert!(said.iter().any(|n| n.contains("[initial_data] file = study/runs/../data/b.values: not here")), "{said:?}");
    // a run without its file does not start, and says all that is missing
    let dir = std::env::temp_dir().join(format!("roemer_no_input_{}", std::process::id()));
    let e = crate::run::runner::run_with(&r, "x", &dir, &[], &Default::default(), |_| {}).unwrap_err().to_string();
    assert!(e.contains("[initial_data] file") && e.contains("there is no such file"), "{e}");
    assert!(!dir.join("x.h5").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// A star whose equation of state is a table that is not here is checked but for what needs the table, and is not built.
#[test]
fn a_file_is_checked_without_its_table() {
    let (table, reg) = ("kind = \"tabulated\"\ntable = \"none.h5\"", Registry::builtin());
    let one = STAR.replace("k = 100.0\n", "").replace("kind = \"gamma_law\"\ngamma = 2.0", table);
    let two = one.replace("kind = \"tov\"\nrho_c = 1.28e-3\n", "kind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [0.0, 0.0, 0.0]\n");
    assert_ne!(one, two);
    for text in [&one, &two] {
        let rf = parse_in(text, Path::new("runs"), reg).unwrap();
        assert!(reg.describe(&rf).contains("a table that is not here"), "{text}");
        reg.check_layout(&rf).unwrap_or_else(|e| panic!("{e}\n{text}"));
        let e = crate::run::runner::initial_masses(&rf, reg).map(|_| ()).unwrap_err();
        assert!(matches!(e, crate::Error::InitialData { .. }) && e.to_string().contains("[fluid.eos] table = runs/none.h5: there is no such file"), "{e}");
    }
}

/// The run files of the repository, by path. None outside it (in the crate published on crates.io).
fn repository_files() -> Vec<(std::path::PathBuf, String)> {
    fn walk(d: &Path, out: &mut Vec<std::path::PathBuf>) {
        for p in std::fs::read_dir(d).unwrap().flatten().map(|e| e.path()) {
            if p.is_dir() {
                if !p.ends_with("results") {
                    walk(&p, out);
                }
            } else if p.extension().is_some_and(|x| x == "toml") {
                out.push(p);
            }
        }
    }
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let dirs = ["benchmarks", "research", "verification", "solver/src/run/runfile/every_key"].map(|d| root.join(d));
    let mut files = Vec::new();
    dirs.iter().filter(|d| d.is_dir()).for_each(|d| walk(d, &mut files));
    files.sort();
    files.into_iter().map(|f| (f.clone(), std::fs::read_to_string(&f).unwrap())).filter(|(_, t)| t.lines().any(|l| l.starts_with("format = "))).collect()
}

/// The settings of a run file of any system, and the file with every default written out.
fn settings(text: &str, folder: &Path) -> Result<(Identity, String), String> {
    let of = |i: Identity, t: String| Ok((i, t));
    if is_gh(text) {
        crate::spacetime::gh::runfile::parse(text).and_then(|r| of(r.identity, r.full_text))
    } else if is_sgb(text) {
        crate::spacetime::sgb::runfile::parse(text).and_then(|r| of(r.identity, r.full_text))
    } else {
        parse_in(text, folder, Registry::builtin()).map_err(|e| e.to_string()).and_then(|r| of(r.identity, r.full_text))
    }
}

/// Every run file of the repository is read, and with every default written out it is the same run. (Tables of matter that are not in the
/// repository, and the kinds of programs of its own, are not looked for.)
#[test]
fn every_run_file_of_the_repository_is_read_and_written_out() {
    let files = repository_files();
    if !Path::new(env!("CARGO_MANIFEST_DIR")).join("../verification").is_dir() {
        return;
    }
    let (mut bad, mut read) = (Vec::new(), 0);
    for (path, text) in &files {
        let folder = path.parent().unwrap();
        let (identity, full) = match settings(text, folder) {
            Ok(x) => x,
            Err(e) if e.contains("No such file or directory") || (e.contains("stationary_trumpet") && text.contains("# Read by gpu/examples/stationary_trumpet.rs")) => continue,
            Err(e) => {
                bad.push(format!("{}: {e}", path.display()));
                continue;
            }
        };
        read += 1;
        match settings(&full, folder) {
            Ok((again, twice)) if again == identity && twice == full => {}
            Ok((again, _)) => bad.push(format!("{}: written out it is another run: {:?}", path.display(), again.may_resume(&identity, "it"))),
            Err(e) => bad.push(format!("{}: written out it is refused: {e}\n{full}", path.display())),
        }
    }
    println!("{read} of {} run files read", files.len());
    assert!(files.len() > 200, "{}", files.len());
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// Every key of `t` with its place (`initial_data.star`) and what it holds; a list of tables is told from a table.
fn places(t: &toml::Table, at: &str, out: &mut std::collections::BTreeSet<(String, &'static str)>) {
    for (k, v) in t {
        let place = if at.is_empty() { k.clone() } else { format!("{at}.{k}") };
        let holds = match v {
            toml::Value::Array(a) if a.first().is_some_and(|x| x.is_table()) => "tables",
            toml::Value::Integer(_) | toml::Value::Float(_) => "a number",
            v => v.type_str(),
        };
        out.insert((place.clone(), holds));
        let inner: Vec<_> = v.as_array().map_or_else(|| vec![v], |a| a.iter().collect());
        inner.into_iter().filter_map(|x| x.as_table()).for_each(|x| places(x, &place, out));
    }
}

/// The pieces of run files in the guide have their keys where the program reads them and with values of the kind it takes: a key stands in
/// the same table, with the same kind of value, in a run file of the repository (`every_key/` has them all). So `[initial_data.star]` for
/// `[[initial_data.star]]` is found. A `key = value` in the text must be such a key of some table.
#[test]
fn the_keys_in_the_guide_stand_in_their_tables() {
    let guide = Path::new(env!("CARGO_MANIFEST_DIR")).join("../docs/guide/src");
    if !guide.is_dir() {
        return;
    }
    let mut known = std::collections::BTreeSet::new();
    repository_files().iter().filter(|(_, t)| t.lines().any(|l| l.starts_with("format = 4"))).for_each(|(_, t)| places(&t.parse().unwrap(), "", &mut known));
    // (keys that take a word beside a number or a list)
    known.extend([("fluid.atmosphere.rho_floor", "a number"), ("device.machine.link.between", "string")].map(|(p, h)| (p.to_string(), h)));
    let last: std::collections::BTreeSet<_> = known.iter().map(|(p, h)| (p.rsplit('.').next().unwrap().to_string(), *h)).collect();
    let (mut bad, mut pieces, mut words) = (Vec::new(), 0, 0);
    for page in std::fs::read_dir(&guide).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|e| e == "md") && !p.ends_with("cluster.md")) {
        let (text, name) = (std::fs::read_to_string(&page).unwrap(), page.file_name().unwrap().to_string_lossy().into_owned());
        for (i, part) in text.split("```").enumerate() {
            if let (1, Some(block)) = (i % 2, part.strip_prefix("toml\n")) {
                let t: toml::Table = block.parse().unwrap_or_else(|e| panic!("{name}: {e}\n{block}"));
                // (Cargo.toml, and tables of extensions)
                if t.contains_key("dependencies") || t.contains_key("extension") {
                    continue;
                }
                pieces += 1;
                let mut here = std::collections::BTreeSet::new();
                places(&t, "", &mut here);
                bad.extend(here.difference(&known).map(|(p, h)| format!("{name}: {p} ({h}) is in no run file\n{block}")));
            } else if i % 2 == 0 {
                for code in part.split('`').skip(1).step_by(2).filter(|c| c.contains(" = ") && c.starts_with(|x: char| x.is_ascii_lowercase())) {
                    let Ok(t) = code.parse::<toml::Table>() else { continue };
                    words += 1;
                    let mut here = std::collections::BTreeSet::new();
                    places(&t, "", &mut here);
                    bad.extend(here.iter().filter(|(p, h)| !p.contains('.') && p != "fmad" && !last.contains(&(p.clone(), *h))).map(|(_, h)| format!("{name}: `{code}`: no key of a run file takes {h}")));
                }
            }
        }
    }
    println!("{pieces} pieces and {words} keys in the text");
    assert!(pieces > 30 && words > 50 && bad.is_empty(), "{pieces} {words}\n{}", bad.join("\n"));
}

/// The guide's and the READMEs' run files are read, and the pieces of run files in them use keys that exist.
#[test]
fn every_run_file_of_the_guide_is_read() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let guide = root.join("docs/guide/src");
    if !guide.is_dir() {
        return;
    }
    let mut pages: Vec<_> = std::fs::read_dir(&guide).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|e| e == "md")).collect();
    pages.extend(["README.md", "python/README.md", "roemer/README.md"].map(|p| root.join(p)));
    let keys = std::fs::read_to_string(guide.join("run-file-keys.md")).unwrap();
    let (mut bad, mut whole, mut parts) = (Vec::new(), 0, 0);
    for page in pages {
        let text = std::fs::read_to_string(&page).unwrap();
        for block in text.split("```toml").skip(1).filter_map(|b| b.split("```").next()) {
            let say = |e: &dyn std::fmt::Display| format!("{}: {e}\n{block}", page.display());
            if block.lines().any(|l| l.starts_with("format = ")) {
                whole += 1;
                match settings(block, Path::new("")) {
                    Err(e) if !e.contains("No such file or directory") && !["scalar", "waves"].iter().any(|x| e.contains(&format!("needs the extension `{x}`"))) => bad.push(say(&e)),
                    _ => {}
                }
                // (a complete example draws no warning)
                if let (false, false, Ok(rf)) = (is_gh(block), is_sgb(block), parse_in(block, Path::new(""), Registry::builtin())) {
                    let notes = crate::run::runner::notes_before(&rf).into_iter().filter(|n| n.starts_with("warning"));
                    bad.extend(rf.warnings().into_iter().chain(notes).map(|w| say(&w)));
                }
                continue;
            }
            let table: toml::Table = match block.parse() {
                Ok(t) => t,
                Err(e) => {
                    bad.push(say(&e));
                    continue;
                }
            };
            for (name, value) in table.iter().filter(|(n, _)| Registry::builtin().section_tables().contains(&n.as_str()) || ["initial_data", "observe"].contains(&n.as_str())) {
                parts += 1;
                let mut open = vec![value];
                while let Some(v) = open.pop() {
                    match v {
                        toml::Value::Array(a) => open.extend(a),
                        toml::Value::Table(t) => {
                            bad.extend(t.keys().filter(|k| !keys.contains(&format!("`{k}`"))).map(|k| say(&format!("[{name}] {k} is no key"))));
                            open.extend(t.values());
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    println!("{whole} run files and {parts} tables read");
    assert!(whole > 10 && parts > 20 && bad.is_empty(), "{whole} {parts} {}", bad.join("\n"));
}

/// A default that changed holds from its version on; a file of older defaults keeps the old one and is told of the new.
#[test]
fn punctures_start_with_a_pre_collapsed_lapse_from_0_17_on() {
    let old = HOLES.replace("initial = \"pre_collapsed\"\n", "");
    let new = old.replace("\"0.16\"", "\"0.17\"");
    assert!(!ok(&old).gauge.pre_collapsed_lapse && ok(&new).gauge.pre_collapsed_lapse);
    assert!(!ok(&with(&new, "gauge", "initial = \"one\"")).gauge.pre_collapsed_lapse);
    assert!(ok(&new).identity.may_resume(&ok(&old).identity, "a.ckpt").unwrap_err().contains("[gauge] initial"));
    let told = |text: &str| notes(text, Path::new(""), Registry::builtin());
    let said = told(&old);
    assert!(matches!(&said[..], [one] if one.starts_with("[gauge] initial: since 0.17 the default is ") && one.contains("this file keeps that of 0.16")), "{said:?}");
    assert_eq!((told(&new), told(HOLES)), (Vec::new(), Vec::new()));
    // no other data are concerned
    let flat = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    assert!(!ok(flat).gauge.pre_collapsed_lapse && !ok(&flat.replace("\"0.16\"", "\"0.17\"")).gauge.pre_collapsed_lapse);
    assert_eq!(told(flat), Vec::<String>::new());
}

/// Any key can have other defaults before a version, and a fault repaired without a change of keys is told to the files that it concerns.
#[test]
fn defaults_and_repairs_have_versions() {
    use crate::run::registry::keys::{File, Preset, Repair, Version, When};
    use crate::run::registry::{KeySpec, KeyType, SectionEntry};
    const OLD: &[(Version, Preset)] = &[(Version(0, 17), Preset::Number(1.0))];
    const KEYS: &[KeySpec] = &[KeySpec::new("weight", KeyType::Number).doc("a weight").or(2.0).before(OLD, When::NotZero("gauge.eta"))];
    let mut reg = Registry::builtin().clone();
    reg.as_owner("toy", |r| r.section(SectionEntry::new("toy", |_| Err("not built".into())).keys(KEYS))).unwrap();
    let text = |version: &str| format!("{}[extension.toy]\n", HOLES.replace("\"0.16\"", &format!("\"{version}\"")));
    let weight = |text: &str| {
        let root = root(text).unwrap();
        let file = File::read(&root, Path::new(""), &reg).unwrap();
        let weight = file.filled(&file.section("extension.toy"))["weight"].as_float().unwrap();
        (weight, file.later_defaults(), file.full_text().contains(&format!("weight = {weight:?}")))
    };
    let (old, said, written) = weight(&text("0.16"));
    assert!(old == 1.0 && written && said.len() == 1 && said[0].contains("since 0.17 the default is 2.0; this file keeps that of 0.16 (1.0)"), "{old} {said:?}");
    assert_eq!(weight(&text("0.17")), (2.0, Vec::new(), true));
    assert_eq!(weight(&format!("{}weight = 3.0\n", text("0.16"))), (3.0, Vec::new(), true));
    // a repair
    let repairs = [
        Repair { since: Version(0, 17), when: When::Is("initial_data.kind", &["punctures"]), say: "the holes" },
        Repair { since: Version(0, 17), when: When::Is("initial_data.kind", &["tov"]), say: "the stars" },
    ];
    let told = |version: &str| {
        let root = root(&text(version)).unwrap();
        File::read(&root, Path::new(""), &reg).unwrap().repairs(&repairs)
    };
    assert_eq!(told("0.16"), ["repaired in 0.17, so that numbers differ from those of 0.16: the holes"]);
    assert_eq!(told("0.17"), Vec::<String>::new());
}
