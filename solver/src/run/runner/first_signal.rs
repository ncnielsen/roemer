//! When the first signal from the outer edge can reach each hole, each star and each sphere on which waves or masses are read: `roemer check`
//! says it ([`lines`]). Nothing here changes a run.
//!
//! The condition at the edge acts from the first step on, and on the outermost three points of the coarsest level. What does not fit it
//! exactly starts a disturbance there at once, without waiting for a wave to come out. It travels inwards from the innermost of these points, with
//! light in the coordinates far from the bodies. Changes of the lapse are faster with 1+log slicing, by √2 (∂_t α = −2α K gives them the speed √(2α)).

use super::reach::spheres;
use super::{follow_positions_in, key_f64};
use crate::run::registry::Registry;
use crate::run::runfile::{InitialDataSpec, RunFile};
use crate::spacetime::z4c::Lapse;

/// The innermost of the edge's points, in cells from the face.
const EDGE_CELLS: f64 = 2.0;

/// The speed of changes of the lapse far from the bodies, in that of light.
fn speed_of_the_lapse(lapse: Lapse) -> f64 {
    match lapse {
        Lapse::OnePlusLog => std::f64::consts::SQRT_2,
        Lapse::Harmonic | Lapse::Frozen => 1.0,
    }
}

/// How much the edge changes the central density of a star at rest: at most a (m/L)^p of it until the time [`WINDOW`] L, with the star's mass m
/// and L half the coarsest box. (fall_off, a, p), without a fall_off for `"sommerfeld"`. Measured, with a blind test (`verification/outer-distance/README.md`).
const CENTRAL_DENSITY: [(Option<f64>, f64, f64); 3] = [(Some(1.0), 6.9250, 2.2404), (None, 32.0254, 2.7565), (Some(3.0), 28.1724, 3.6560)];
const WINDOW: f64 = 2.2;
/// The distances L/m between which it was measured.
const MEASURED: (f64, f64) = (8.570, 34.282);

/// What a signal can reach, and how far it has to go.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Reached {
    pub what: String,
    /// From the innermost of the edge's points; 0 for what reaches into the edge.
    pub distance: f64,
}

/// The holes and stars of `rf` at their places at the start, by their middles, and the spheres of its observers.
/// Nothing where no edge acts: periodic boxes, universes, and a spacetime that is not evolved.
pub(crate) fn reached(rf: &RunFile, reg: &Registry) -> Result<Vec<Reached>, String> {
    let g = &rf.grid;
    if g.periodic || rf.evolution.cowling || crate::spacetime::cosmology::run::is_cosmological(rf) {
        return Ok(Vec::new());
    }
    let start = ((g.points - 1) as f64 / 2.0 - EDGE_CELLS) * g.spacing;
    let holes = rf.initial_data.puncture_positions().len();
    // (a body off the middle is nearer to one face of the cube)
    let nearest = |p: [f64; 3]| (0..3).map(|a| start - (p[a] - g.centre[a]).abs()).fold(f64::INFINITY, f64::min).max(0.0);
    let name = if holes > 0 {
        "black hole"
    } else if rf.initial_data.is_star() {
        "star"
    } else {
        "body"
    };
    let bodies = follow_positions_in(rf, reg)?;
    let numbered = bodies.len() > 1;
    let mut all: Vec<Reached> = bodies.into_iter().enumerate().map(|(i, p)| Reached { what: format!("the middle of {}", if numbered { format!("{name} {}", i + 1) } else { format!("the {name}") }), distance: nearest(p) }).collect();
    // (an observer of the worldtube has its radius in its own key)
    let tubes = rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "cce_worldtube").map(|(i, o)| (i, key_f64(o, "radius", f64::NAN)));
    let radii = spheres(rf).into_iter().map(|(i, r, _)| (i, r)).chain(tubes.filter(|t| t.1.is_finite()));
    all.extend(radii.map(|(i, r)| Reached { what: format!("the sphere of radius {r} of [[observe {}]] {}", i + 1, rf.observe[i].kind), distance: (start - r).max(0.0) }));
    Ok(all)
}

/// The lines of `roemer check`: where the edge is, and for everything of [`reached`] the earliest time of a signal, against the end of the run.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn lines(rf: &RunFile, reg: &Registry) -> crate::Result<Vec<String>> {
    let all = reached(rf, reg)?;
    if all.is_empty() {
        return Ok(Vec::new());
    }
    let (g, t_end) = (&rf.grid, rf.evolution.t_end);
    let lapse = speed_of_the_lapse(rf.gauge.params.gauge.lapse);
    let mut said = vec![format!("the outer edge is {} from the middle of the grid and disturbs the run a little from the start; how long its first signal needs at least:", number((g.points - 1) as f64 / 2.0 * g.spacing))];
    let expect = expected(rf, all[0].distance / lapse);
    for Reached { what, distance } in all {
        let (light, first) = (distance, distance / lapse);
        let times = if lapse > 1.0 { format!("{} (changes of the lapse), {} (light and gravitational waves)", number(first), number(light)) } else { number(light) };
        let end = match (first < t_end, light < t_end) {
            (false, _) => format!("not before the run ends at {}", number(t_end)),
            (true, false) => format!("light not before the run ends at {}", number(t_end)),
            (true, true) => format!("the run ends at {}", number(t_end)),
        };
        said.push(format!("  to {what}: {times}; {end}"));
    }
    said.extend(expect);
    Ok(said)
}

/// The error to expect in the central density, for what was measured: one star at rest at the middle, a polytrope with Γ = 2, of an edge that was tried.
/// Nothing where the first signal does not come before the end.
fn expected(rf: &RunFile, first: f64) -> Option<String> {
    let g = &rf.grid;
    let (k, rho_c, position) = match &rf.initial_data {
        InitialDataSpec::Tov { k, gamma, rho_c, pressure_factor, velocity, eos: None, .. } if *gamma == 2.0 && *pressure_factor == 1.0 && *velocity == 0.0 => (*k, *rho_c, [0.0; 3]),
        InitialDataSpec::Stars { gamma, stars, eos: None, .. } if *gamma == 2.0 && stars.len() == 1 && stars[0].velocity == [0.0; 3] => (stars[0].k, stars[0].rho_c, stars[0].position),
        _ => return None,
    };
    let edge = (g.points - 1) as f64 / 2.0 * g.spacing;
    let power = rf.evolution.radpower();
    let &(_, a, p) = CENTRAL_DENSITY.iter().find(|r| r.0 == power)?;
    if first >= rf.evolution.t_end || (0..3).any(|i| (position[i] - g.centre[i]).abs() > g.spacing) {
        return None;
    }
    let mass = crate::hydro::fluid3d::Tov::solve(k, 2.0, rho_c).mass;
    let far = edge / mass;
    if far < MEASURED.0 * 0.999 || far > MEASURED.1 * 1.001 {
        return Some(format!("  the edge is {} star masses away; how much it changes the central density was measured only from {} to {}", number(far), number(MEASURED.0), number(MEASURED.1)));
    }
    let percent = 100.0 * a * far.powf(-p);
    let digits = if percent < 1.0 { 2 } else { 1 };
    let until = if rf.evolution.t_end > WINDOW * edge { format!(" until the time {}; what it does later was not measured", number(WINDOW * edge)) } else { String::new() };
    Some(format!("  expect it to change the central density by up to {percent:.digits$} %{until} (from runs of two stars at rest on coarse grids)"))
}

/// To a tenth, without a zero after the point.
fn number(v: f64) -> String {
    format!("{}", (10.0 * v).round() / 10.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::runfile::parse;

    fn said(text: &str) -> Vec<String> {
        lines(&parse(text).unwrap_or_else(|e| panic!("{e}\n{text}")), Registry::builtin()).unwrap()
    }

    /// Edge at 24 with a spacing of 1: the signal starts at 22.
    fn holes(grid: &str, data: &str, gauge: &str, t_end: f64, observe: &str) -> String {
        format!("format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.0\npoints = 49\nlevels = 4\n{grid}[initial_data]\nkind = \"punctures\"\n{data}[gauge]\ninitial = \"pre_collapsed\"\n{gauge}\n[evolution]\nt_end = {t_end:?}\n[evolution.damping]\nkappa1 = 0.02\n{observe}")
    }

    const AT_REST: &str = "[[initial_data.puncture]]\nbare_mass = 1.25\nposition = [0.0625, 0.0625, 0.0625]\n";

    #[test]
    fn a_hole_and_its_spheres() {
        let waves = "[[observe]]\nkind = \"waves\"\nevery = 1.0\nradii = [6.0, 12.0]\n[[observe]]\nkind = \"constraints\"\nevery = 1.0\n[[observe]]\nkind = \"adm\"\nevery = 1.0\nradius = 16.0\n";
        let found = said(&holes("", AT_REST, "eta = 1.0", 12.0, waves));
        assert_eq!(found[0], "the outer edge is 24 from the middle of the grid and disturbs the run a little from the start; how long its first signal needs at least:");
        assert_eq!(found[1], "  to the middle of the black hole: 15.5 (changes of the lapse), 21.9 (light and gravitational waves); not before the run ends at 12");
        assert_eq!(found[2], "  to the sphere of radius 6 of [[observe 1]] waves: 11.3 (changes of the lapse), 16 (light and gravitational waves); light not before the run ends at 12");
        assert_eq!(found[3], "  to the sphere of radius 12 of [[observe 1]] waves: 7.1 (changes of the lapse), 10 (light and gravitational waves); the run ends at 12");
        assert_eq!(found[4], "  to the sphere of radius 16 of [[observe 3]] adm: 4.2 (changes of the lapse), 6 (light and gravitational waves); the run ends at 12");
        assert_eq!(found.len(), 5);
        // the lapse of harmonic slicing is as fast as light
        let harmonic = said(&holes("", AT_REST, "lapse = \"harmonic\"\nshift = \"frozen\"", 12.0, ""));
        assert_eq!(harmonic[1], "  to the middle of the black hole: 21.9; not before the run ends at 12");
        // no line looks like the progress of a run
        assert!(found.iter().all(|l| !l.contains("t = ")));
    }

    #[test]
    fn each_body_from_the_face_nearest_to_it() {
        let two = "[[initial_data.puncture]]\nbare_mass = 1.25\nposition = [4.0625, 0.0625, 0.0625]\n[[initial_data.puncture]]\nbare_mass = 1.25\nposition = [-2.9375, 0.0625, -6.9375]\n";
        let r = |grid: &str| reached(&parse(&holes(grid, two, "eta = 1.0", 12.0, "")).unwrap(), Registry::builtin()).unwrap();
        assert_eq!(r("").iter().map(|r| r.distance).collect::<Vec<_>>(), [22.0 - 4.0625, 22.0 - 6.9375]);
        assert_eq!(r("")[1].what, "the middle of black hole 2");
        // about the grid's own middle
        assert_eq!(r("centre = [4.0, 0.0, 0.0]\n")[0].distance, 22.0 - 0.0625);
        // one more coarse level: 48, and the signal starts at 44
        let far = parse(&holes("", two, "eta = 1.0", 12.0, "").replace("spacing = 1.0", "spacing = 2.0").replace("levels = 4", "levels = 5")).unwrap();
        assert_eq!(reached(&far, Registry::builtin()).unwrap()[0].distance, 44.0 - 4.0625);
    }

    #[test]
    fn stars_and_what_has_no_edge() {
        let star = |boundary: &str, evolution: &str, gauge: &str| format!("format = 4\ndefaults = \"0.18\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 65\n{boundary}[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n{gauge}[evolution]\nt_end = 100.0\n{evolution}");
        let free = said(&star("", "[evolution.damping]\nkappa1 = 0.02\n", "[gauge]\neta = 2.0\n"));
        assert_eq!(free[1], "  to the middle of the star: 10.6 (changes of the lapse), 15 (light and gravitational waves); the run ends at 100");
        assert_eq!(said(&star("", "cowling = true\n", "")), Vec::<String>::new());
        let boson = "format = 4\ndefaults = \"0.18\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = 1.0\npoints = 21\nlevels = 2\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 1.0\n[evolution]\nt_end = 4.0\n[evolution.damping]\nkappa1 = 0.02\n";
        assert_eq!(said(boson)[1], "  to the middle of the body: 5.7 (changes of the lapse), 8 (light and gravitational waves); not before the run ends at 4");
        let universe = "format = 4\ndefaults = \"0.17\"\nsystem = \"cosmology\"\n[grid]\npoints = 32\nspacing = 0.19634954084936207\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[evolution]\nt_end = 2.0\nformulation = \"bssn\"\n";
        assert_eq!(said(universe), Vec::<String>::new());
    }

    /// The error is told for the stars, the edges and the distances that were measured, and for nothing else.
    #[test]
    fn the_error_to_expect_of_a_star() {
        let star = |spacing: f64, levels: usize, boundary: &str, data: &str, t_end: f64| {
            said(&format!("format = 4\ndefaults = \"0.18\"\nsystem = \"fluid\"\n[grid]\nspacing = {spacing:?}\npoints = 25\nlevels = {levels}\n[boundary]\n{boundary}\n[initial_data]\n{data}[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-11\n[gauge]\neta = 0.5\n[evolution]\nt_end = {t_end:?}\n[evolution.damping]\nkappa1 = 0.02\n"))
        };
        let (tov, rate) = ("kind = \"tov\"\nk = 100.0\nrho_c = 1.28e-3\n", "kind = \"interior_rate\"");
        let error = |lines: &[String]| {
            let l = lines.iter().find(|l| l.contains("expect it"))?;
            l.split("up to ").nth(1)?.split(' ').next()?.parse::<f64>().ok()
        };
        // the measured values, edge at 24: 1.19, 1.27 and 0.071 %; what is told is never less, and at most twice as much
        for (boundary, measured) in [(rate, 1.190), ("kind = \"sommerfeld\"", 1.270), ("kind = \"interior_rate\"\nfall_off = 3.0", 0.0710)] {
            let lines = star(2.0, 2, boundary, tov, 52.0);
            let told = error(&lines).unwrap_or_else(|| panic!("{lines:?}"));
            assert!(told > 0.99 * measured && told < 2.0 * measured, "{boundary}: {told} for {measured}");
            assert!(!lines.last().unwrap().contains("until the time"));
        }
        assert!(star(2.0, 2, rate, tov, 100.0).last().unwrap().contains("until the time 52.8; what it does later was not measured"));
        // too far for a number, or before any signal
        assert!(star(16.0, 5, rate, tov, 400.0).last().unwrap().contains("the edge is 137.1 star masses away; how much it changes the central density was measured only from 8.6 to 34.3"));
        assert_eq!(star(2.0, 2, rate, tov, 10.0).len(), 2);
        // another edge, a star that moves, two stars
        assert_eq!(star(2.0, 2, "kind = \"interior_rate\"\nfall_off = 2.0", tov, 52.0).len(), 2);
        let one = |x: f64, v: f64| format!("[[initial_data.star]]\nk = 100.0\nrho_c = 1.28e-3\nposition = [{x:?}, 0.0, 0.0]\nvelocity = [{v:?}, 0.0, 0.0]\n");
        let stars = |all: &str| star(4.0, 3, rate, &format!("kind = \"stars\"\n{all}"), 100.0);
        assert!(error(&stars(&one(0.0, 0.0))).is_some());
        assert!(error(&stars(&one(0.0, 0.1))).is_none());
        assert!(error(&stars(&(one(-15.0, 0.0) + &one(15.0, 0.0)))).is_none());
    }

    /// The numbers here are those that were kept before the blind test.
    #[test]
    fn the_rule_is_the_one_measured() {
        // (the published crate comes without the repository's results)
        let Ok(kept) = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/outer-distance/results/rule_star.json")) else { return };
        let number = |name: &str, key: &str| -> f64 {
            let of = kept.split(&format!("\"central density, {name}\"")).nth(1).unwrap();
            of.split(&format!("\"{key}\": ")).nth(1).unwrap().split([',', '\n']).next().unwrap().trim().parse().unwrap()
        };
        for (name, (_, a, p)) in ["rate", "sommerfeld", "cubed"].into_iter().zip(CENTRAL_DENSITY) {
            assert!((number(name, "a") / a - 1.0).abs() < 1e-3 && (number(name, "p") - p).abs() < 1e-3, "{name}");
            assert!((number(name, "nearest") - MEASURED.0).abs() < 1e-2 && (number(name, "farthest") - MEASURED.1).abs() < 1e-2);
        }
    }
}
