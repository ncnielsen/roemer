//! Keys that a run file may spell but that would change nothing in its run: refused by name when a format-3 file is
//! read ([`refuse`]), so that no key is dropped without a message. Which keys: those the system that runs the file
//! never reads (found by running small files of every kind with and without each key and comparing the outputs' bits).
//!
//! A format-2 file is read as it always was (its keys are part of the checkpoint identity of the runs made with it);
//! `roemer check` prints the same findings as notes.

use super::{InitialDataSpec, ObserveSpec, RunFile};

/// The first key of `root` (a format-3 file, read as `rf`) that has no effect on its run, as the error.
pub(super) fn refuse(root: &toml::Table, rf: &RunFile) -> Result<(), String> {
    find(root, rf).into_iter().next().map_or(Ok(()), Err)
}

/// Every key of `root` (format 3, read as `rf`) that has no effect on its run, one message each.
pub(super) fn find(root: &toml::Table, rf: &RunFile) -> Vec<String> {
    let mut found = Vec::new();
    let table = |name: &str| root.get(name).and_then(|t| t.as_table());
    let given = |name: &str, key: &str| table(name).is_some_and(|t| t.contains_key(key));
    let id = &rf.initial_data;
    let kind = table("initial_data").and_then(|t| t.get("kind")).and_then(|k| k.as_str()).unwrap_or_default();
    // a star on one level: the vertex-centred fluid about the origin (systems::point_star)
    let point_star = id.is_star() && !crate::run::runner::refined_fluid_run(rf);
    if given("grid", "follow_from") && rf.grid.follow.is_none() {
        found.push("[grid] follow_from has no effect without follow: give [grid] follow, or leave follow_from out".into());
    }
    if given("grid", "centre") && point_star && rf.grid.centre != [0.0; 3] {
        found.push("[grid] centre has no effect for a star on one level (its grid is centred on the star): leave it out, or use levels ≥ 2".into());
    }
    if rf.grid.centre != [0.0; 3] && crate::spacetime::cosmology::run::is_cosmological(rf) {
        found.push("[grid] centre has no effect in a cosmological run (its box goes from 0 on along each axis): leave it out".into());
    }
    if given("evolution", "outer_edge") && rf.grid.periodic {
        found.push("[evolution] outer_edge has no effect with [grid] boundary = \"periodic\" (the box has no edge): leave it out".into());
    }
    if given("evolution", "join_order") && rf.grid.levels < 2 {
        found.push("[evolution] join_order has no effect with one level (nothing is joined): leave it out, or use [grid] levels ≥ 2".into());
    }
    if given("gauge", "eta") && rf.gauge.params.gauge.shift.eta().is_none() {
        found.push("[gauge] eta has no effect with this shift (it damps the Gamma driver, shift = \"gamma-driver\"): leave it out".into());
    }
    if rf.gauge.params.damping.divide_by_lapse && rf.gauge.params.damping.kappa1 == 0.0 {
        found.push("[evolution.damping] divide_by_lapse has no effect with kappa1 = 0 (there is no damping to divide): leave it out, or give a kappa1".into());
    }
    let p = &rf.gauge.params;
    if p.dissipation_weight != Default::default() && rf.evolution.dissipation == 0.0 && p.ko_shift_weight == 0.0 && !rf.evolution.cowling {
        found.push("[evolution] dissipation_weight has no effect with dissipation = 0 (there is no dissipation to weight): leave it out, or give a dissipation".into());
    }
    // these kinds bring their own lapse and shift and have no others to choose from
    if given("gauge", "initial") && ["tov", "stars", "boson_star", "proca_star"].contains(&kind) {
        found.push(format!("[gauge] initial has no effect with kind = \"{kind}\": the run starts with the lapse and shift of the initial data; leave it out"));
    }
    if rf.evolution.cowling {
        let gauge = ["lapse", "shift", "eta"].map(|k| ("gauge", k));
        let evolution = ["formulation", "damping", "dissipation", "dissipation_shift_weight", "impose_algebraic_constraints", "ricci_gamma", "dissipation_weight", "outer_edge"].map(|k| ("evolution", k));
        for (t, k) in gauge.into_iter().chain(evolution) {
            if given(t, k) {
                found.push(format!("[{t}] {k} has no effect with [evolution] cowling = true (the spacetime is not evolved): leave it out"));
            }
        }
    }
    if given("fluid", "prolongation") && point_star {
        found.push("[fluid] prolongation has no effect for a star on one level (nothing is prolonged): leave it out, or use [grid] levels ≥ 2".into());
    }
    if let Some(m) = &rf.evolution.mhd
        && [m.field.a_b, m.field.b_max, m.field.e_mag].iter().all(|a| a.is_none())
    {
        for k in ["p_cut", "n_s"] {
            if given("fluid", k) {
                found.push(format!("[fluid] {k} has no effect without an initial field (it is that field's shape): give a_b, b_max or e_mag, or leave it out"));
            }
        }
    }
    if let Some(a) = &rf.grid.adaptive
        && a.settings.criterion == crate::mesh::refinement_tree::RefineCriterion::None
        && table("grid").and_then(|g| g.get("adaptive")).and_then(|a| a.as_table()).is_some_and(|a| a.contains_key("threshold"))
    {
        found.push("[grid.adaptive] threshold has no effect with criterion = \"none\": leave it out".into());
    }
    if let InitialDataSpec::Xcts(x) = id
        && given("initial_data", "lapse_at_puncture")
        && (x.star.is_some() || !x.solved_gauge)
    {
        found.push(
            match x.star.is_some() {
                true => "[initial_data] lapse_at_puncture has no effect with a star (it is the black holes' punctures' lapse): leave it out",
                false => "[initial_data] lapse_at_puncture has no effect without the solve's own lapse ([gauge] initial = \"from-data\", the default of this kind): leave one of the two out",
            }
            .into(),
        );
    }
    for (i, o) in rf.observe.iter().enumerate() {
        found.extend(of_observer(o, rf, point_star).into_iter().map(|m| format!("[[observe {}]] {}: {m}", i + 1, o.kind)));
    }
    // (and spheres that would take in points where the grid has no value)
    found.extend(crate::run::runner::reach::too_near(rf));
    found
}

/// The keys of a built-in observer that its system does not read, and levels that do not exist (which would be read as the
/// nearest one).
fn of_observer(o: &ObserveSpec, rf: &RunFile, point_star: bool) -> Vec<String> {
    let mut found = Vec::new();
    let has = |k: &str| o.keys.contains_key(k);
    let star = rf.initial_data.is_star();
    if ["constraints", "horizon"].contains(&o.kind.as_str())
        && let Some(l) = o.integer("level")
        && !(1..=rf.grid.levels).contains(&l)
    {
        found.push(format!("level = {l}: the grid has levels 1 to {}", rf.grid.levels));
    }
    if o.kind == "track" && matches!(rf.initial_data, InitialDataSpec::Flat) {
        found.push("nothing to track: kind = \"flat\" has neither punctures nor stars".into());
    }
    if o.kind == "tracers" {
        // each placement's own keys (without the key placement: the one of count, points and positions that is given)
        let own: &[&str] = match o.keys.get("placement").and_then(|p| p.as_str()) {
            Some("lattice") => &["points", "box_min", "box_max", "rho_min"],
            Some("positions") => &["positions"],
            Some(_) => &["count", "rho_min"],
            None if has("points") => &["points", "box_min", "box_max", "rho_min"],
            None if has("positions") => &["positions"],
            None => &["count", "rho_min"],
        };
        for k in ["count", "points", "box_min", "box_max", "positions", "rho_min"] {
            if has(k) && !own.contains(&k) {
                found.push(format!("{k} has no effect with this placement of the tracers (it takes {})", own.join(", ")));
            }
        }
    }
    if o.kind == "horizon" {
        // the search for a common horizon of several black holes
        let common = rf.initial_data.puncture_positions().len() >= 2 && !has("puncture");
        for k in ["max_separation", "retry_shrink"] {
            if has(k) && !common {
                found.push(format!("{k} has no effect here: it belongs to the search for the common horizon of two or more black holes (without the key puncture)"));
            }
        }
        for k in ["centre", "fast_below_lapse", "fast_every"] {
            if has(k) && (point_star || !star) {
                found.push(format!("{k} has no effect here: it belongs to the search in a star on refined levels"));
            }
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use crate::run::runfile::{notes, parse};

    const HOLE: &str = "format = 3\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 2\n#grid\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial = \"pre-collapsed\"\n#gauge\n[evolution]\nt_end = 1.0\n#evolution\n[[observe]]\nkind = \"horizon\"\n#observe\n";
    const STAR: &str = "format = 3\n[grid]\nspacing = 1.0\npoints = 25\n#grid\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[fluid]\n#fluid\n[gauge]\n#gauge\n[evolution]\nt_end = 1.0\n#evolution\n[[observe]]\nkind = \"horizon\"\n#observe\n";

    /// `text` with `line` at the marker `#at`.
    fn with(text: &str, at: &str, line: &str) -> String {
        assert!(text.contains(&format!("#{at}\n")));
        text.replacen(&format!("#{at}\n"), &format!("{line}\n#{at}\n"), 1)
    }

    /// Every refused key is named in the message, and the same file without it is read.
    #[test]
    fn keys_without_effect_are_refused_by_name() {
        let refined = with(STAR, "grid", "levels = 2");
        let cowling = with(&refined, "evolution", "cowling = true");
        let undamped = with(&refined, "evolution", "dissipation = 0.0");
        let two = HOLE.replace("[gauge]\ninitial", "[[initial_data.puncture]]\nmass = 1.0\nposition = [1.05, 0.05, 0.05]\n[gauge]\ninitial");
        let mhd = with(&refined, "fluid", "mhd = true");
        let tracers = |keys: &str| with(STAR, "observe", &format!("[[observe]]\nkind = \"tracers\"\n{keys}"));
        let xcts = STAR.replace("kind = \"tov\"\nrho_c", "kind = \"xcts\"\n#id\n[initial_data.star]\nrho_c");
        let xcts_holes = HOLE.replace("kind = \"punctures\"", "kind = \"xcts\"\n#id");
        let boson = "format = 3\n[grid]\nspacing = 0.8\npoints = 17\n[initial_data]\nkind = \"boson_star\"\npotential = \"mini\"\n[[initial_data.star]]\ncentral_amplitude = 0.07\n[gauge]\n#gauge\n[evolution]\nt_end = 1.0\n";
        let flat = "format = 3\n[grid]\nspacing = 0.4\npoints = 25\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n#observe\n";
        let cosmology = "format = 3\n[grid]\npoints = 10\nspacing = 0.6283185307179586\nboundary = \"periodic\"\n#grid\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nh0 = 5.0\n[evolution]\nt_end = 0.4\n#evolution\n";
        let periodic = HOLE.replace("levels = 2", "boundary = \"periodic\"");
        let adaptive = with(HOLE, "grid", "[grid.adaptive]\ncriterion = \"none\"\npuncture_points = 9\n#adaptive");
        let one_level = &HOLE.replace("levels = 2\n", "");
        let harmonic = with(HOLE, "gauge", "shift = \"harmonic\"");
        let cases: &[(&str, &str, &str, &str)] = &[
            (HOLE, "grid", "follow_from = 1", "[grid] follow_from"),
            (STAR, "grid", "centre = [0.5, 0.0, 0.0]", "[grid] centre"),
            (cosmology, "grid", "centre = [0.5, 0.0, 0.0]", "[grid] centre"),
            (&harmonic, "gauge", "eta = 1.0", "[gauge] eta"),
            (STAR, "gauge", "initial = \"one\"", "[gauge] initial"),
            (&refined, "gauge", "initial = \"pre-collapsed\"", "[gauge] initial"),
            (boson, "gauge", "initial = \"pre-collapsed\"", "[gauge] initial"),
            (&cowling, "gauge", "lapse = \"harmonic\"", "[gauge] lapse"),
            (&cowling, "gauge", "shift = \"frozen\"", "[gauge] shift"),
            (&cowling, "gauge", "eta = 1.0", "[gauge] eta"),
            (&cowling, "evolution", "formulation = \"bssn\"", "[evolution] formulation"),
            (&cowling, "evolution", "damping = { kappa1 = 0.1 }", "[evolution] damping"),
            (&cowling, "evolution", "dissipation = 0.2", "[evolution] dissipation"),
            (&cowling, "evolution", "dissipation_shift_weight = 0.3", "[evolution] dissipation_shift_weight"),
            (&cowling, "evolution", "impose_algebraic_constraints = true", "[evolution] impose_algebraic_constraints"),
            (&cowling, "evolution", "impose_algebraic_constraints = false", "[evolution] impose_algebraic_constraints"),
            (&cowling, "evolution", "ricci_gamma = \"evolved\"", "[evolution] ricci_gamma"),
            (&cowling, "evolution", "dissipation_weight = \"sqrt-chi\"", "[evolution] dissipation_weight"),
            (&cowling, "evolution", "dissipation_weight = \"one\"", "[evolution] dissipation_weight"),
            (&undamped, "evolution", "dissipation_weight = \"sqrt-chi\"", "[evolution] dissipation_weight"),
            (&cowling, "evolution", "ricci_gamma = \"from-metric\"\ndissipation_weight = \"sqrt-chi\"", "[evolution] ricci_gamma"),
            (&undamped, "evolution", "ricci_gamma = \"from-metric\"\ndissipation_weight = \"sqrt-chi\"", "[evolution] dissipation_weight"),
            (&cowling, "evolution", "outer_edge = \"sommerfeld\"", "[evolution] outer_edge"),
            (&cowling, "evolution", "outer_edge = \"interior-rate\"", "[evolution] outer_edge"),
            (&periodic, "evolution", "outer_edge = \"sommerfeld\"", "[evolution] outer_edge"),
            (&periodic, "evolution", "outer_edge = \"interior-rate\"", "[evolution] outer_edge"),
            (cosmology, "evolution", "outer_edge = \"sommerfeld\"", "[evolution] outer_edge"),
            (cosmology, "evolution", "outer_edge = \"interior-rate\"", "[evolution] outer_edge"),
            (one_level, "evolution", "join_order = 6", "[evolution] join_order"),
            (one_level, "evolution", "join_order = 4", "[evolution] join_order"),
            (STAR, "fluid", "prolongation = \"mc\"", "[fluid] prolongation"),
            (&mhd, "fluid", "p_cut = 0.1", "[fluid] p_cut"),
            (&mhd, "fluid", "n_s = 1", "[fluid] n_s"),
            (&adaptive, "adaptive", "threshold = 0.5", "[grid.adaptive] threshold"),
            (&xcts, "id", "lapse_at_puncture = 0.5", "[initial_data] lapse_at_puncture"),
            (&xcts_holes, "id", "lapse_at_puncture = 0.5", "[initial_data] lapse_at_puncture"),
            (HOLE, "observe", "level = 3", "level = 3"),
            (HOLE, "observe", "level = 0", "level = 0"),
            (HOLE, "observe", "max_separation = 3.0", "max_separation"),
            (HOLE, "observe", "retry_shrink = 0.9", "retry_shrink"),
            (&two, "observe", "centre = [0.0, 0.0, 0.0]", "centre"),
            (&two, "observe", "fast_every = 0.1", "fast_every"),
            (STAR, "observe", "fast_below_lapse = 0.5", "fast_below_lapse"),
            (&refined, "observe", "max_separation = 3.0", "max_separation"),
            (&tracers("count = 4"), "observe", "box_min = [0.0, 0.0, 0.0]", "box_min"),
            (&tracers("positions = [[1.0, 0.0, 0.0]]"), "observe", "rho_min = 1e-4", "rho_min"),
            (flat, "observe", "[[observe]]\nkind = \"track\"", "track"),
        ];
        for (text, at, line, name) in cases {
            parse(text).unwrap_or_else(|e| panic!("without {line}: {e}\n{text}"));
            let e = parse(&with(text, at, line)).map(|_| ()).expect_err(line).to_string();
            assert!(e.contains(name), "{line}: {e}");
        }
        // where the same keys act they are read
        for (text, at, line) in [
            (HOLE, "grid", "follow = 1\nfollow_from = 1"),
            (STAR, "grid", "centre = [0.0, 0.0, 0.0]"),
            (HOLE, "gauge", "eta = 1.0"),
            (&refined, "evolution", "dissipation = 0.2"),
            (&refined, "evolution", "impose_algebraic_constraints = true"),
            (HOLE, "evolution", "impose_algebraic_constraints = false"),
            (HOLE, "evolution", "ricci_gamma = \"evolved\""),
            (&refined, "evolution", "ricci_gamma = \"from-metric\""),
            (&refined, "evolution", "dissipation_weight = \"sqrt-chi\""),
            (&undamped, "evolution", "dissipation_weight = \"sqrt-chi\"\ndissipation_shift_weight = 1.0"),
            (HOLE, "evolution", "dissipation_weight = \"one\""),
            (&refined, "evolution", "ricci_gamma = \"from-metric\"\ndissipation_weight = \"sqrt-chi\""),
            (HOLE, "evolution", "outer_edge = \"sommerfeld\""),
            (HOLE, "evolution", "outer_edge = \"interior-rate\""),
            (HOLE, "evolution", "join_order = 6"),
            (&refined, "evolution", "join_order = 4"),
            (STAR, "evolution", "outer_edge = \"sommerfeld\""),
            (&refined, "evolution", "outer_edge = \"sommerfeld\""),
            (&refined, "fluid", "prolongation = \"mc\""),
            (&refined, "observe", "centre = [0.5, 0.0, 0.0]\nfast_below_lapse = 0.5\nfast_every = 0.5"),
            (&two, "observe", "max_separation = 3.0\nretry_shrink = 0.9\nlevel = 2"),
            (&mhd, "fluid", "b_max = 1e-4\np_cut = 0.1"),
        ] {
            parse(&with(text, at, line)).unwrap_or_else(|e| panic!("{line}: {e}"));
        }
    }

    /// The periodic boundary of a star, which was ignored: refused in both formats, and for run files built in code.
    #[test]
    fn a_stars_periodic_boundary_is_refused_by_name() {
        let refused = |e: String| assert!(e.contains("[grid] boundary = \"periodic\"") && e.contains("\"tov\""), "{e}");
        refused(parse(&with(STAR, "grid", "boundary = \"periodic\"")).map(|_| ()).expect_err("format 3").to_string());
        refused(parse(&with(&STAR.replace("format = 3", "format = 2"), "grid", "boundary = \"periodic\"")).map(|_| ()).expect_err("format 2").to_string());
        let mut rf = parse(STAR).unwrap();
        rf.grid.periodic = true;
        refused(crate::run::runner::validate(&rf).expect_err("in code").to_string());
        // one level of vacuum has it
        parse(&HOLE.replace("levels = 2", "boundary = \"periodic\"")).unwrap();
    }

    /// `[evolution] outer_edge = "sommerfeld"` where nothing has an outer edge, or none is evolved: refused in format 2 as well (no older
    /// file has the key), and for run files built in code.
    #[test]
    fn an_outer_edge_that_is_not_there_is_refused_in_both_formats_and_in_code() {
        let periodic = HOLE.replace("levels = 2", "boundary = \"periodic\"");
        let cowling = with(&with(STAR, "grid", "levels = 2"), "evolution", "cowling = true");
        for (text, why) in [(&periodic, "periodic"), (&cowling, "cowling")] {
            let refused = |e: String| assert!(e.contains("[evolution] outer_edge = \"sommerfeld\"") && e.contains(why), "{e}");
            let key = with(text, "evolution", "outer_edge = \"sommerfeld\"");
            refused(parse(&key).map(|_| ()).expect_err("format 3").to_string());
            let two = key.replace("format = 3", "format = 2").replace("[gauge]\ninitial = \"pre-collapsed\"", "[gauge]\ninitial_lapse = \"pre-collapsed\"");
            parse(&two.replace("outer_edge = \"sommerfeld\"\n", "")).unwrap();
            refused(parse(&two).map(|_| ()).expect_err("format 2").to_string());
            let mut rf = parse(text).unwrap();
            rf.evolution.outer_edge = crate::spacetime::z4c_grid::OuterEdge::Sommerfeld;
            refused(crate::run::runner::validate(&rf).expect_err("in code").to_string());
        }
    }

    /// A format-2 file with such a key is read as before (its checkpoints' identity holds the key); the notes name it.
    #[test]
    fn a_format_2_file_is_read_with_a_note() {
        let two = "format = 2\n[grid]\nspacing = 0.4\npoints = 25\n[initial_data]\nkind = \"flat\"\n[gauge]\nshift = \"frozen\"\neta = 3.0\n[evolution]\nt_end = 1.0\n";
        assert_eq!(parse(two).unwrap().gauge.unused_eta, Some(3.0));
        assert!(notes(two).iter().any(|n| n.contains("[gauge] eta has no effect")), "{:?}", notes(two));
    }
}
