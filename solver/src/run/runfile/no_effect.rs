//! Keys that a run file may spell but that would change nothing in its run, or could not do what they say, because of the grid's numbers.
//! (Those that depend on other keys only have their conditions in their rows of the table, [`crate::run::registry::table`].)

use super::{InitialDataSpec, RunFile};

/// Every such key of `rf`, one message each.
pub(super) fn find(rf: &RunFile) -> Vec<String> {
    let mut found = Vec::new();
    for (i, o) in rf.observe.iter().enumerate() {
        let mut say = |m: String| found.push(format!("[[observe {}]] {}: {m}", i + 1, o.kind));
        // a level that does not exist (it would be read as the nearest one)
        if ["constraints", "horizon"].contains(&o.kind.as_str())
            && let Some(l) = o.integer("level")
            && !(1..=rf.grid.levels).contains(&l)
        {
            say(format!("level = {l}: the grid has levels 1 to {}", rf.grid.levels));
        }
        if o.kind == "track" && matches!(rf.initial_data, InitialDataSpec::Flat) {
            say("nothing to track: kind = \"flat\" has neither punctures nor stars".into());
        }
    }
    // (and spheres that would take in points where the grid has no value)
    found.extend(crate::run::runner::reach::too_near(rf));
    found
}

#[cfg(test)]
mod tests {
    use crate::run::runfile::parse;

    const HOLE: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\nr0 = 1.0\n";
    const STAR: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"horizon\"\nevery = 1.0\nr0 = 1.0\n";

    /// `text` with `lines` added to its table `[at]` (which it has, once), or at the end when `at` is empty.
    fn with(text: &str, at: &str, lines: &str) -> String {
        if at.is_empty() {
            return format!("{text}{lines}\n");
        }
        let head = format!("[{at}]\n");
        assert_eq!(text.matches(&head).count(), 1, "[{at}] in\n{text}");
        text.replacen(&head, &format!("{head}{lines}\n"), 1)
    }

    /// Every refused key is named in the message, and the same file without it is read.
    #[test]
    fn keys_without_effect_are_refused_by_name() {
        let refined = with(STAR, "grid", "levels = 2");
        let cowling = refined.replace("[gauge]\neta = 2.0\n", "").replace("[evolution.damping]\nkappa1 = 0.02\n", "").replace("t_end = 1.0", "t_end = 1.0\ncowling = true");
        let undamped = with(&refined, "evolution", "dissipation = 0.0");
        let two = HOLE.replace("[gauge]", "[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [1.05, 0.05, 0.05]\n[gauge]");
        let two = two.replace("kind = \"horizon\"", "kind = \"horizon\"\nbody = \"common\"");
        let mhd = format!("{refined}[fluid.magnetic]\n");
        let tracers = |keys: &str| format!("{STAR}[[observe]]\nkind = \"tracers\"\nevery = 1.0\n{keys}\n");
        let xcts = STAR.replace("kind = \"tov\"\nrho_c", "kind = \"xcts\"\n[[initial_data.star]]\nrho_c");
        let xcts_holes = HOLE.replace("kind = \"punctures\"", "kind = \"xcts\"");
        let boson = "format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = 0.8\npoints = 17\n[complex_scalar]\npotential = \"mini\"\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.07\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
        let flat = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 25\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
        let cosmology = "format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 10\nspacing = 0.6283185307179586\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nh0 = 5.0\nseed = 1\n[evolution]\nt_end = 0.4\nformulation = \"bssn\"\n";
        let periodic = format!("{}[boundary]\nkind = \"periodic\"\n", HOLE.replace("levels = 2\n", ""));
        let adaptive = format!("{HOLE}[grid.adaptive]\nevery_steps = 4\ncriterion = \"none\"\npuncture_points = 9\n");
        let one_level = &HOLE.replace("levels = 2\n", "");
        let harmonic = with(&HOLE.replace("eta = 2.0\n", ""), "gauge", "shift = \"harmonic\"");
        let cases: &[(&str, &str, &str, &str)] = &[
            (STAR, "grid", "centre = [0.5, 0.0, 0.0]", "[grid] centre"),
            (cosmology, "grid", "centre = [0.5, 0.0, 0.0]", "[grid] centre"),
            (&harmonic, "gauge", "eta = 1.0", "[gauge] eta"),
            (STAR, "gauge", "initial = \"one\"", "[gauge] initial"),
            (&refined, "gauge", "initial = \"pre_collapsed\"", "[gauge] initial"),
            (boson, "gauge", "initial = \"pre_collapsed\"", "[gauge] initial"),
            (&cowling, "", "[gauge]\nlapse = \"harmonic\"", "[gauge] lapse"),
            (&cowling, "", "[gauge]\nshift = \"frozen\"", "[gauge] shift"),
            (&cowling, "", "[gauge]\neta = 1.0", "[gauge] eta"),
            (&cowling, "evolution", "formulation = \"bssn\"", "[evolution] formulation"),
            (&cowling, "", "[evolution.damping]\nkappa1 = 0.1", "[evolution.damping]"),
            (&cowling, "evolution", "dissipation = 0.2", "[evolution] dissipation"),
            (&cowling, "evolution", "dissipation_shift_weight = 0.3", "[evolution] dissipation_shift_weight"),
            (&cowling, "evolution", "impose_algebraic_constraints = true", "[evolution] impose_algebraic_constraints"),
            (&cowling, "evolution", "ricci_gamma = \"evolved\"", "[evolution] ricci_gamma"),
            (&cowling, "evolution", "dissipation_weight = \"sqrt_chi\"", "[evolution] dissipation_weight"),
            (&undamped, "evolution", "dissipation_weight = \"sqrt_chi\"", "[evolution] dissipation_weight"),
            (&undamped, "evolution", "ricci_gamma = \"from_metric\"\ndissipation_weight = \"sqrt_chi\"", "[evolution] dissipation_weight"),
            (&cowling, "", "[boundary]\nkind = \"sommerfeld\"", "[boundary] kind"),
            (&cowling, "", "[boundary]\nkind = \"interior_rate\"", "[boundary] kind"),
            (&cowling, "", "[boundary]\nfall_off = 3.0", "[boundary] fall_off"),
            (HOLE, "", "[boundary]\nkind = \"sommerfeld\"\nfall_off = 3.0", "[boundary] fall_off"),
            (one_level, "evolution", "join_order = 6", "[evolution] join_order"),
            (one_level, "evolution", "join_order = 4", "[evolution] join_order"),
            (one_level, "evolution", "join_uncopied = 1", "[evolution] join_uncopied"),
            (one_level, "evolution", "join_refill = true", "[evolution] join_refill"),
            (HOLE, "evolution", "join_refill = true", "[evolution] join_refill"),
            (STAR, "", "[fluid]\nprolongation = \"mc\"", "[fluid] prolongation"),
            (&mhd, "fluid.magnetic", "p_cut = 0.1", "[fluid.magnetic] p_cut"),
            (&mhd, "fluid.magnetic", "n_s = 1", "[fluid.magnetic] n_s"),
            (&adaptive, "grid.adaptive", "threshold = 0.5", "[grid.adaptive] threshold"),
            (&xcts, "initial_data", "lapse_at_puncture = 0.5", "[initial_data] lapse_at_puncture"),
            (&xcts_holes, "initial_data", "lapse_at_puncture = 0.5", "[initial_data] lapse_at_puncture"),
            (HOLE, "", "level = 3", "level = 3"),
            (HOLE, "", "level = 0", "level = 0"),
            (HOLE, "", "max_separation = 3.0", "max_separation"),
            (HOLE, "", "retry_shrink = 0.9", "retry_shrink"),
            (&two, "", "fast_every = 0.1", "fast_every"),
            (STAR, "", "fast_below_lapse = 0.5", "fast_below_lapse"),
            (&refined, "", "max_separation = 3.0", "max_separation"),
            (&tracers("count = 4"), "", "box_min = [0.0, 0.0, 0.0]", "box_min"),
            (&tracers("positions = [[1.0, 0.0, 0.0]]"), "", "rho_min = 1e-4", "rho_min"),
            (flat, "", "[[observe]]\nkind = \"track\"\nevery = 1.0", "track"),
        ];
        for (text, at, line, name) in cases {
            parse(text).unwrap_or_else(|e| panic!("without {line}: {e}\n{text}"));
            let e = parse(&with(text, at, line)).map(|_| ()).expect_err(line).to_string();
            assert!(e.contains(name), "{line}: {e}");
        }
        // where the same keys act they are read
        for (text, at, line) in [
            (HOLE, "", "[grid.follow]\nbody = 1\nfirst_level = 2"),
            (STAR, "grid", "centre = [0.0, 0.0, 0.0]"),
            (&refined, "evolution", "dissipation = 0.2"),
            (&refined, "evolution", "impose_algebraic_constraints = true"),
            (HOLE, "evolution", "impose_algebraic_constraints = false"),
            (HOLE, "evolution", "ricci_gamma = \"evolved\""),
            (&refined, "evolution", "ricci_gamma = \"from_metric\""),
            (&refined, "evolution", "dissipation_weight = \"sqrt_chi\""),
            (&undamped, "evolution", "dissipation_weight = \"sqrt_chi\"\ndissipation_shift_weight = 1.0"),
            (HOLE, "evolution", "dissipation_weight = \"one\""),
            (&refined, "evolution", "ricci_gamma = \"from_metric\"\ndissipation_weight = \"sqrt_chi\""),
            (HOLE, "", "[boundary]\nkind = \"sommerfeld\""),
            (HOLE, "", "[boundary]\nkind = \"interior_rate\""),
            (HOLE, "", "[boundary]\nfall_off = 3.0"),
            (STAR, "", "[boundary]\nkind = \"interior_rate\"\nfall_off = 3.0"),
            (HOLE, "evolution", "join_order = 6"),
            (&refined, "evolution", "join_order = 4"),
            (STAR, "", "[boundary]\nkind = \"sommerfeld\""),
            (&refined, "", "[boundary]\nkind = \"sommerfeld\""),
            (&refined, "", "[fluid]\nprolongation = \"mc\""),
            (&refined, "", "centre = [0.5, 0.0, 0.0]\nfast_below_lapse = 0.5\nfast_every = 0.5"),
            (&two, "", "max_separation = 3.0\nretry_shrink = 0.9\nlevel = 2"),
            (&mhd, "fluid.magnetic", "b_max = 1e-4\np_cut = 0.1"),
        ] {
            parse(&with(text, at, line)).unwrap_or_else(|e| panic!("{line}: {e}"));
        }
        parse(&periodic).unwrap();
    }

    /// The periodic boundary of a star is refused, for run files changed in code too.
    #[test]
    fn a_stars_periodic_boundary_is_refused_by_name() {
        let e = parse(&format!("{STAR}[boundary]\nkind = \"periodic\"\n")).map(|_| ()).unwrap_err().to_string();
        assert!(e.contains("[boundary] kind"), "{e}");
        let mut rf = parse(STAR).unwrap();
        rf.grid.periodic = true;
        let e = crate::run::runner::validate(&rf).unwrap_err().to_string();
        assert!(e.contains("[boundary] kind = \"periodic\"") && e.contains("\"tov\""), "{e}");
    }

    /// An outer edge where there is none, or none is evolved, in a run file changed in code.
    #[test]
    fn an_outer_edge_that_is_not_there_is_refused_in_code() {
        let periodic = format!("{}[boundary]\nkind = \"periodic\"\n", HOLE.replace("levels = 2\n", ""));
        let cowling = with(STAR, "grid", "levels = 2").replace("[gauge]\neta = 2.0\n", "").replace("[evolution.damping]\nkappa1 = 0.02\n", "").replace("t_end = 1.0", "t_end = 1.0\ncowling = true");
        for (text, why) in [(&periodic, "periodic"), (&cowling, "cowling")] {
            let mut rf = parse(text).unwrap();
            rf.evolution.outer_edge = crate::spacetime::z4c_grid::OuterEdge::Sommerfeld;
            let e = crate::run::runner::validate(&rf).unwrap_err().to_string();
            assert!(e.contains("[boundary] kind = \"sommerfeld\"") && e.contains(why), "{e}");
            rf.evolution.outer_edge = Default::default();
            rf.evolution.outer_edge_fall_off = 3.0;
            let e = crate::run::runner::validate(&rf).unwrap_err().to_string();
            assert!(e.contains("[boundary] fall_off"), "{e}");
        }
    }
}
